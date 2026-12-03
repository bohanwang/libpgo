import importlib.util
import runpy
import sys
from pathlib import Path

import numpy as np
import pytest

import pypgo


PROJECT_ROOT = Path(__file__).resolve().parents[2]
EXAMPLES_DIR = PROJECT_ROOT / "examples"
TORUS_VEG = EXAMPLES_DIR / "torus.veg"
SCRIPTS_DIR = PROJECT_ROOT / "src" / "python" / "pypgo"

TET_VERTICES = np.array(
    [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ],
    dtype=np.float32,
)
TET_ELEMENTS = np.array([[0, 1, 2, 3]], dtype=np.int32)

TRI_VERTICES = TET_VERTICES[:3].copy()
TRI_ELEMENTS = np.array([[0, 1, 2]], dtype=np.int32)


def _load_torus_mesh():
    tetmesh = pypgo.create_tetmeshgeo_from_file(str(TORUS_VEG))
    try:
        vertices = pypgo.tetmeshgeo_get_vertices(tetmesh)
        tets = pypgo.tetmeshgeo_get_tets(tetmesh)
    finally:
        pypgo.destroy_tetmeshgeo(tetmesh)

    return np.reshape(vertices, (-1, 3)), np.reshape(tets, (-1, 4))


def _build_repeated_mesh(vertices: np.ndarray, tets: np.ndarray, repeats: int = 10):
    repeated_vertices = np.concatenate([vertices for _ in range(repeats)], axis=0)
    repeated_tets = np.concatenate(
        [tets + repeat_index * len(vertices) for repeat_index in range(repeats)],
        axis=0,
    )

    tetmesh = pypgo.create_tetmeshgeo(
        repeated_vertices.flatten().astype(np.float32),
        repeated_tets.flatten().astype(np.int32),
    )
    return tetmesh, repeated_vertices, repeated_tets


@pytest.mark.parametrize("path", [TORUS_VEG])
def test_can_load_tetmesh_from_example_file(path: Path):
    assert path.is_file(), f"missing test fixture: {path}"

    vertices, tets = _load_torus_mesh()

    assert vertices.ndim == 2
    assert vertices.shape[1] == 3
    assert vertices.shape[0] > 0
    assert np.isfinite(vertices).all()

    assert tets.ndim == 2
    assert tets.shape[1] == 4
    assert tets.shape[0] > 0
    assert np.issubdtype(tets.dtype, np.integer)


def test_python_api_smoke_workflow():
    vertices, tets = _load_torus_mesh()
    tetmesh, repeated_vertices, repeated_tets = _build_repeated_mesh(vertices, tets)

    try:
        laplacian = pypgo.create_element_laplacian_matrix(tetmesh, 0, 9, 0)
        try:
            row_indices = pypgo.sparse_matrix_get_row_indices(laplacian)
            col_indices = pypgo.sparse_matrix_get_col_indices(laplacian)
            values = pypgo.sparse_matrix_get_values(laplacian)

            assert pypgo.sparse_matrix_get_num_entries(laplacian) > 0
            assert row_indices.shape == col_indices.shape == values.shape
            assert row_indices.ndim == 1
            assert np.isfinite(values).all()
            assert np.max(values) > 0
        finally:
            pypgo.destroy_sparse_matrix(laplacian)

        biharmonic = pypgo.create_tet_biharmonic_gradient_matrix(tetmesh, 1, 0)
        try:
            row_indices = pypgo.sparse_matrix_get_row_indices(biharmonic)
            col_indices = pypgo.sparse_matrix_get_col_indices(biharmonic)
            values = pypgo.sparse_matrix_get_values(biharmonic)

            assert pypgo.sparse_matrix_get_num_entries(biharmonic) > 0
            assert row_indices.shape == col_indices.shape == values.shape
            assert row_indices.ndim == 1
            assert np.isfinite(values).all()
            assert np.max(values) > 0
        finally:
            pypgo.destroy_sparse_matrix(biharmonic)

        gradient_mats = pypgo.create_tet_gradient_per_element_matrix(tetmesh)
        assert gradient_mats.ndim == 3
        assert gradient_mats.shape[0] == repeated_tets.shape[0]
        # The C API fills a 9x12 element gradient matrix in Eigen's column-major
        # storage, and the Python binding exposes that buffer as a C-contiguous
        # (12, 9) array for each tet. Transposing recovers the mathematical 9x12
        # element gradient used throughout libpgo.
        assert gradient_mats.shape[1:] == (12, 9)
        assert np.isfinite(gradient_mats).all()

        first_gradient = np.transpose(gradient_mats[0, :, :])
        assert first_gradient.shape == (9, 12)
        assert np.isfinite(first_gradient).all()
        assert np.max(np.abs(first_gradient)) > 0
        assert repeated_vertices.shape[0] == vertices.shape[0] * 10
    finally:
        pypgo.destroy_tetmeshgeo(tetmesh)


def _create_unit_tetmesh(elements=TET_ELEMENTS):
    return pypgo.create_tetmesh(
        TET_VERTICES.ravel(),
        elements.ravel(),
        1.0e5,
        0.45,
        1000.0,
    )


def test_tetmesh_update_and_file_round_trip(tmp_path: Path):
    tetmesh = _create_unit_tetmesh()
    translated_vertices = TET_VERTICES + np.array([1.0, 2.0, 3.0], dtype=np.float32)
    updated_tetmesh = pypgo.update_tetmesh_vertices(tetmesh, translated_vertices)
    output_path = tmp_path / "unit-tet.veg"

    try:
        # The caller's array keeps its shape.
        assert translated_vertices.shape == (4, 3)
        np.testing.assert_allclose(
            pypgo.get_tetmesh_vertex_positions(updated_tetmesh),
            translated_vertices,
        )
        np.testing.assert_allclose(
            pypgo.get_tetmesh_vertex_positions(tetmesh),
            TET_VERTICES,
        )
        np.testing.assert_array_equal(
            pypgo.get_tetmesh_element_indices(updated_tetmesh),
            TET_ELEMENTS,
        )
        pypgo.save_tetmesh_to_file(updated_tetmesh, str(output_path))

        loaded_tetmesh = pypgo.create_tetmesh_from_file(str(output_path))
        try:
            np.testing.assert_allclose(
                pypgo.get_tetmesh_vertex_positions(loaded_tetmesh),
                translated_vertices,
            )
            np.testing.assert_array_equal(
                pypgo.get_tetmesh_element_indices(loaded_tetmesh),
                TET_ELEMENTS,
            )
        finally:
            pypgo.destroy_tetmesh(loaded_tetmesh)
    finally:
        pypgo.destroy_tetmesh(updated_tetmesh)
        pypgo.destroy_tetmesh(tetmesh)


def test_tetmesh_update_rejects_wrong_vertex_count():
    tetmesh = _create_unit_tetmesh()
    try:
        with pytest.raises(ValueError, match="row count"):
            pypgo.update_tetmesh_vertices(tetmesh, TET_VERTICES[:3])
        with pytest.raises(ValueError, match="shape"):
            pypgo.update_tetmesh_vertices(tetmesh, TET_VERTICES.ravel())
    finally:
        pypgo.destroy_tetmesh(tetmesh)


def test_tetmesh_update_rejects_a_null_handle():
    with pytest.raises(ValueError, match="null"):
        pypgo.update_tetmesh_vertices(pypgo.TetMesh(), TET_VERTICES)


def test_tetmesh_creation_forcecasts_integer_elements():
    tetmesh = _create_unit_tetmesh(TET_ELEMENTS.astype(np.int64))
    try:
        np.testing.assert_array_equal(
            pypgo.get_tetmesh_element_indices(tetmesh),
            TET_ELEMENTS,
        )
    finally:
        pypgo.destroy_tetmesh(tetmesh)


def test_mesh_creation_rejects_malformed_flat_arrays():
    with pytest.raises(ValueError, match="multiple of 3"):
        pypgo.create_tetmeshgeo(
            TET_VERTICES.ravel()[:-1],
            TET_ELEMENTS.ravel(),
        )

    with pytest.raises(ValueError, match="multiple of 4"):
        pypgo.create_tetmesh(
            TET_VERTICES.ravel(),
            TET_ELEMENTS.ravel()[:-1],
            1.0e5,
            0.45,
            1000.0,
        )

    with pytest.raises(ValueError, match="multiple of 3"):
        pypgo.create_trimeshgeo(
            TRI_VERTICES.ravel(),
            TRI_ELEMENTS.ravel()[:-1],
        )


def test_run_sim_from_config_reports_a_missing_config(tmp_path: Path):
    assert pypgo.run_sim_from_config(str(tmp_path / "missing.json")) != 0


def _load_script(name: str):
    # The command-line scripts live next to the extension sources and are not
    # installed as modules, so load them from their files.
    spec = importlib.util.spec_from_file_location(f"_pgo_script_{name}", SCRIPTS_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_run_sim_script_forwards_the_config_and_status(monkeypatch: pytest.MonkeyPatch):
    calls = []

    def fake_run_sim_from_config(config):
        calls.append(config)
        return 3

    monkeypatch.setattr(pypgo, "run_sim_from_config", fake_run_sim_from_config)
    module = _load_script("pgo_run_sim")
    assert module.main(["config.json"]) == 3
    assert calls == ["config.json"]

    # Run as a script, the status becomes the process exit code.
    monkeypatch.setattr(sys, "argv", ["pgo_run_sim.py", "config.json"])
    with pytest.raises(SystemExit) as exit_info:
        runpy.run_path(str(SCRIPTS_DIR / "pgo_run_sim.py"), run_name="__main__")
    assert exit_info.value.code == 3


def test_dump_abc_script_forwards_the_arguments_and_status(monkeypatch: pytest.MonkeyPatch):
    calls = []

    def fake_convert_animation_to_abc(config, output_folder):
        calls.append((config, output_folder))
        return 1

    monkeypatch.setattr(pypgo, "convert_animation_to_abc", fake_convert_animation_to_abc)
    module = _load_script("pgo_dump_abc")
    assert module.main(["anim.json", "out"]) == 1
    assert calls == [("anim.json", "out")]


@pytest.mark.parametrize(
    "script, argv",
    [
        ("pgo_run_sim", []),
        ("pgo_dump_abc", []),
        ("pgo_dump_abc", ["anim.json"]),
    ],
)
def test_scripts_print_usage_for_missing_arguments(script: str, argv, capsys: pytest.CaptureFixture):
    module = _load_script(script)
    with pytest.raises(SystemExit) as exit_info:
        module.main(argv)
    assert exit_info.value.code == 2
    assert "usage:" in capsys.readouterr().err
