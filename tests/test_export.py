"""Tests for the GeoParquet export."""

import datetime

import geopandas as gpd
import h5py
import numpy as np
import pytest

from conftest import (
    CLOSURE_AMBIGUITY_AT_UNRELIABLE,
    NODATA_ONCE,
    UNRELIABLE_TWICE,
    VELOCITY_M_PER_YEAR,
    add_unwrapping_output,
    write_tif,
)
from postprocessing import export
from postprocessing.attributes import MODEL_COLUMNS
from postprocessing.export import (
    ExportError,
    count_unreliable_components,
    dem_error_at_subpixel,
    estimate_model_parameters_in_chunks,
    export_points,
    los_unit_vector,
    shift_in_meters,
)
from postprocessing.run_outputs import find_run_outputs
from postprocessing.timeseries_model import estimate_model_parameters

WAVELENGTH = 0.05546576
# Fitting fewer points at once changes the size of the matrix products, so BLAS
# may use another code path and round the last digit differently (seen as 1e-16
# differences on some CPUs). A wrong chunk would differ by far more than this.
ROUNDING_TOLERANCE = 1e-9


def test_masked_export_writes_only_pixels_in_mintpys_mask(run_dir, tmp_path):
    output = tmp_path / "out.parquet"
    count = export_points(find_run_outputs(run_dir), output, WAVELENGTH)
    points = gpd.read_parquet(output)
    # 6 x 5 grid, first row outside the mask
    assert count == len(points) == 25
    assert points["row"].min() == 1
    assert points.crs.to_string() == "OGC:CRS84"
    assert np.allclose(points.geometry.x, points["lon"])


def test_values_are_converted_to_mm(run_dir, tmp_path):
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH)
    points = gpd.read_parquet(output)
    assert np.allclose(points["velocity_mintpy"], VELOCITY_M_PER_YEAR * 1000)
    assert np.allclose(points["D20220101"], 0.0)
    expected_last = VELOCITY_M_PER_YEAR * 1000 * 24 / 365.25
    assert np.allclose(points["D20220125"], expected_last, atol=1e-4)
    # CRLB 0.1 rad -> wavelength / (4 pi) * 0.1 in mm
    assert np.allclose(points["D20220113_crlb"], WAVELENGTH / (4 * np.pi) * 0.1 * 1000)
    # dem_error is not available in this run and therefore left out
    assert "dem_error" not in points.columns


def test_all_pixels_includes_unmasked_but_not_pixels_without_position(run_dir, tmp_path):
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH, all_pixels=True)
    points = gpd.read_parquet(output)
    assert len(points) == 29  # 30 pixels, pixel (0, 0) has no position
    water = points[(points["row"] == 5) & (points["col"] == 4)]
    assert water["is_water"].item() == 1
    assert water["water_fraction"].item() == pytest.approx(0.9)


def test_excluded_groups_are_left_out(run_dir, tmp_path):
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH,
                  excluded=["displacement_crlb", "model", "phase_linking"])
    columns = set(gpd.read_parquet(output).columns)
    assert "D20220113_crlb" not in columns and "mean_velocity" not in columns
    assert "similarity" not in columns and "D20220113" in columns


def test_existing_output_needs_overwrite(run_dir, tmp_path):
    output = tmp_path / "out.parquet"
    output.write_text("")
    with pytest.raises(ExportError, match="overwrite"):
        export_points(find_run_outputs(run_dir), output, WAVELENGTH)


def test_los_unit_vector_points_west_and_up_for_ascending():
    east, north, up = los_unit_vector(np.array([35.0]), np.array([102.0]))
    assert east[0] < 0 and up[0] > 0
    assert east[0] ** 2 + north[0] ** 2 + up[0] ** 2 == pytest.approx(1.0)


def _add_subpixel_output(run_dir, shape=(6, 5)):
    """Write the pipeline's subpixel/ GeoTIFFs: one PS at (2, 3), NaN elsewhere.

    The PS sits 1e-5 deg north and 2e-5 deg east of its pixel center.
    """
    from conftest import write_tif
    import h5py

    with h5py.File(run_dir / "mintpy" / "inputs" / "geometryRadar.h5", "r") as geometry:
        lat = geometry["latitude"][()].astype(np.float64)
        lon = geometry["longitude"][()].astype(np.float64)
    layers = {name: np.full(shape, np.nan) for name in (
        "latitude", "longitude", "height", "range_offset", "azimuth_offset",
        "range_offset_std", "azimuth_offset_std", "valid_dates", "on_peak")}
    values = {"latitude": lat[2, 3] + 1e-5, "longitude": lon[2, 3] + 2e-5, "height": 201.0,
              "range_offset": 0.3, "azimuth_offset": -0.4, "range_offset_std": 0.05,
              "azimuth_offset_std": 0.06, "valid_dates": 3, "on_peak": 1}
    for name, value in values.items():
        layers[name][2, 3] = value
        dtype = np.float64 if name in ("latitude", "longitude") else np.float32
        write_tif(run_dir / "subpixel" / f"{name}.tif", layers[name].astype(dtype))


def test_subpixel_columns_are_written_when_the_step_ran(run_dir, tmp_path):
    _add_subpixel_output(run_dir)
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH)
    points = gpd.read_parquet(output)

    ps = points[(points["row"] == 2) & (points["col"] == 3)].iloc[0]
    assert ps["lat_subpixel"] == pytest.approx(ps["lat"] + 1e-5, abs=1e-6)
    assert ps["shift_north"] == pytest.approx(1e-5 * 111_200, rel=0.01)
    assert ps["shift_east"] == pytest.approx(2e-5 * 74_300, rel=0.01)
    assert ps["subpixel_on_peak"] == 1 and ps["subpixel_valid_dates"] == 3
    assert ps["azimuth_offset"] == pytest.approx(-0.4)
    # Original position columns stay the pixel center; the point geometry too.
    assert ps.geometry.y == pytest.approx(ps["lat"])
    # Pixels without PS have empty sub-pixel columns.
    others = points[~((points["row"] == 2) & (points["col"] == 3))]
    assert others["lat_subpixel"].isna().all() and others["shift_east"].isna().all()


def test_no_subpixel_output_leaves_the_columns_out_without_warning(run_dir, tmp_path, caplog):
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH)
    columns = set(gpd.read_parquet(output).columns)
    assert not columns & {"lat_subpixel", "shift_east", "range_offset", "subpixel_on_peak"}
    assert not any("lat_subpixel" in record.message for record in caplog.records
                   if record.levelname == "WARNING")


def test_subpixel_group_can_be_excluded(run_dir, tmp_path):
    _add_subpixel_output(run_dir)
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH, excluded=["subpixel"])
    assert "shift_east" not in gpd.read_parquet(output).columns


def test_dem_error_is_written_when_mintpy_estimated_it(run_dir, tmp_path):
    from conftest import write_h5
    write_h5(run_dir / "mintpy" / "demErr.h5", {"dem": np.full((6, 5), 2.5, dtype=np.float32)})
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH)
    assert np.allclose(gpd.read_parquet(output)["dem_error"], 2.5)


def test_shift_in_meters_matches_known_distances():
    east, north = shift_in_meters(np.array([48.2]), np.array([16.3]),
                                  np.array([48.2 + 1e-5]), np.array([16.3 + 1e-5]))
    # At 48.2 deg: 1 deg latitude ~ 111.2 km, 1 deg longitude ~ 74.3 km.
    assert north[0] == pytest.approx(1.1120, abs=0.001)
    assert east[0] == pytest.approx(0.7429, abs=0.001)


@pytest.mark.parametrize("range_looks, expected_spacing", [(None, 9.3), ("4", 9.3 / 4)])
def test_dem_error_subpixel_removes_the_range_offset_part(run_dir, tmp_path, range_looks,
                                                          expected_spacing):
    from conftest import write_h5
    import h5py

    _add_subpixel_output(run_dir)
    write_h5(run_dir / "mintpy" / "demErr.h5", {"dem": np.full((6, 5), 2.5, dtype=np.float32)})
    if range_looks is not None:
        # RANGE_PIXEL_SIZE is the output grid spacing; with strides it is RLOOKS x full resolution.
        with h5py.File(run_dir / "mintpy" / "timeseries.h5", "a") as timeseries:
            timeseries.attrs["RLOOKS"] = range_looks
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH)
    points = gpd.read_parquet(output)

    ps = points[(points["row"] == 2) & (points["col"] == 3)].iloc[0]
    # range_offset 0.3 samples, incidence 35 degrees (see _add_subpixel_output and conftest)
    expected = 2.5 - 0.3 * expected_spacing * np.cos(np.deg2rad(35.0))
    assert ps["dem_error_subpixel"] == pytest.approx(expected, abs=1e-5)
    assert ps["dem_error"] == pytest.approx(2.5)
    others = points[~((points["row"] == 2) & (points["col"] == 3))]
    assert others["dem_error_subpixel"].isna().all()


def test_dem_error_subpixel_needs_mintpys_dem_error(run_dir, tmp_path):
    _add_subpixel_output(run_dir)
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH)
    columns = set(gpd.read_parquet(output).columns)
    assert "shift_east" in columns and "dem_error_subpixel" not in columns


def test_dem_error_at_subpixel_formula():
    result = dem_error_at_subpixel(np.array([1.0]), np.array([-0.5]), np.array([60.0]), 2.33)
    assert result[0] == pytest.approx(1.0 + 0.5 * 2.33 * 0.5)


def _point(points, pixel):
    """Return the row of the point at radar pixel (row, col)."""
    return points[(points["row"] == pixel[0]) & (points["col"] == pixel[1])].iloc[0]


def test_unwrapping_counts_are_written(run_dir, tmp_path):
    add_unwrapping_output(run_dir)
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH)
    points = gpd.read_parquet(output)

    assert _point(points, UNRELIABLE_TWICE)["conncomp_zero_count"] == 2
    assert _point(points, NODATA_ONCE)["conncomp_zero_count"] == 1
    assert _point(points, UNRELIABLE_TWICE)["closure_ambiguity_count"] == \
        CLOSURE_AMBIGUITY_AT_UNRELIABLE
    others = points[~points["row"].isin([UNRELIABLE_TWICE[0], NODATA_ONCE[0]])]
    assert (others["conncomp_zero_count"] == 0).all()
    assert (others["closure_ambiguity_count"] == 0).all()
    assert str(points["conncomp_zero_count"].dtype) == "int16"


def test_unwrapping_group_can_be_excluded(run_dir, tmp_path):
    add_unwrapping_output(run_dir)
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH, excluded=["unwrapping"])
    columns = set(gpd.read_parquet(output).columns)
    assert not columns & {"conncomp_zero_count", "closure_ambiguity_count"}


def test_runs_without_unwrapping_output_leave_the_columns_out(run_dir, tmp_path):
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH)
    columns = set(gpd.read_parquet(output).columns)
    assert not columns & {"conncomp_zero_count", "closure_ambiguity_count"}


def test_conncomp_rasters_on_another_grid_are_left_out(run_dir, tmp_path, caplog):
    add_unwrapping_output(run_dir)
    write_tif(run_dir / "dolphin" / "unwrapped" / "20220101_20220201.unw.conncomp.tif",
              np.ones((3, 3), np.uint16))
    output = tmp_path / "out.parquet"
    export_points(find_run_outputs(run_dir), output, WAVELENGTH)
    columns = set(gpd.read_parquet(output).columns)
    assert "conncomp_zero_count" not in columns and "closure_ambiguity_count" in columns
    assert any("connected-component" in record.message for record in caplog.records)


def test_count_unreliable_components_reads_only_the_requested_rows(run_dir):
    add_unwrapping_output(run_dir)
    files = find_run_outputs(run_dir).conncomp_files
    count = count_unreliable_components(files, UNRELIABLE_TWICE[0], NODATA_ONCE[0] + 1)
    assert count.shape == (NODATA_ONCE[0] + 1 - UNRELIABLE_TWICE[0], 5)
    assert count[0, UNRELIABLE_TWICE[1]] == 2
    assert count[-1, NODATA_ONCE[1]] == 1
    assert count.sum() == 3


def test_model_fit_in_chunks_gives_the_same_values():
    # Two years of 12-day dates, so the seasonal terms are fitted too.
    dates = [datetime.date(2020, 1, 6) + datetime.timedelta(days=12 * i) for i in range(61)]
    rng = np.random.default_rng(1)
    # (points, dates) view of a (dates, points) array, as in export_points.
    displacement_mm = rng.normal(size=(len(dates), 23)).T
    displacement_mm[3, 10:20] = np.nan   # a point with gaps
    displacement_mm[7, 5:] = np.nan      # a point with too few dates
    whole = estimate_model_parameters(dates, displacement_mm, WAVELENGTH, True)
    chunked = estimate_model_parameters_in_chunks(dates, displacement_mm, WAVELENGTH, True,
                                                  chunk_points=5)
    assert whole.keys() == chunked.keys()
    for name in whole:
        np.testing.assert_allclose(chunked[name], whole[name], rtol=ROUNDING_TOLERANCE,
                                   atol=ROUNDING_TOLERANCE, err_msg=name)


def test_export_with_small_model_chunks_writes_the_same_points(run_dir, tmp_path, monkeypatch):
    outputs = find_run_outputs(run_dir)
    # The test run moves every pixel the same way. Scale each pixel differently,
    # so a chunk written to the wrong points would change the model columns.
    with h5py.File(outputs.timeseries_file, "r+") as file:
        series = file["timeseries"]
        series[...] = series[...] * np.arange(1, series[0].size + 1).reshape(series.shape[1:])
    export_points(outputs, tmp_path / "whole.parquet", WAVELENGTH)
    monkeypatch.setattr(export, "MODEL_CHUNK_POINTS", 4)  # the 25 points in 7 chunks
    export_points(outputs, tmp_path / "chunked.parquet", WAVELENGTH)
    whole = gpd.read_parquet(tmp_path / "whole.parquet")
    chunked = gpd.read_parquet(tmp_path / "chunked.parquet")
    assert whole["mean_velocity"].notna().all()
    assert list(chunked.columns) == list(whole.columns)
    model_columns = [name for name in whole.columns if name in MODEL_COLUMNS]
    other_columns = [name for name in whole.columns if name not in MODEL_COLUMNS]
    assert model_columns
    assert chunked[other_columns].equals(whole[other_columns])
    for name in model_columns:
        assert chunked[name].dtype == whole[name].dtype, name
        np.testing.assert_allclose(chunked[name], whole[name], rtol=ROUNDING_TOLERANCE,
                                   atol=ROUNDING_TOLERANCE, err_msg=name)
