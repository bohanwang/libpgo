#include "pypgo.h"

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

#include <Eigen/Dense>

#include <iostream>
#include <chrono>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace py = pybind11;

#define STRINGIFY(x) #x
#define MACRO_STRINGIFY(x) STRINGIFY(x)

namespace
{
// Every binding that takes a handle goes through this check: a default-
// constructed, failed or destroyed wrapper holds nullptr, and the C API
// dereferences its handles unchecked.
template<typename Handle>
Handle requireHandle(Handle handle, const char *typeName)
{
  if (handle == nullptr)
    throw py::value_error(std::string(typeName) + " handle is null (never created, or already destroyed)");
  return handle;
}

// Frees the handle once and resets the wrapper, so destroying twice (or
// destroying a default-constructed wrapper) is a no-op.
template<typename Wrapper, typename Destroy>
void destroyHandle(Wrapper &wrapper, Destroy destroy)
{
  if (wrapper.handle != nullptr) {
    destroy(wrapper.handle);
    wrapper.handle = nullptr;
  }
}
}  // namespace

void pypgo_init(py::module &m)
{
  py::class_<TetMeshGeo> TetMeshGeo_class(m, "TetMeshGeo");
  TetMeshGeo_class.def(py::init<>());

  py::class_<TriMeshGeo> TriMeshGeo_class(m, "TriMeshGeo");
  TriMeshGeo_class.def(py::init<>());

  py::class_<TetMesh> TetMesh_class(m, "TetMesh");
  TetMesh_class.def(py::init<>());

  py::class_<SmoothRSEnergy> SmoothRSEnergy_class(m, "SmoothRSEnergy");
  SmoothRSEnergy_class.def(py::init<>());

  py::class_<SparseMatrix> SparseMatrix_class(m, "SparseMatrix");
  SparseMatrix_class.def(py::init<>());

  using pyArrayFloat = py::array_t<float, py::array::c_style | py::array::forcecast>;
  using pyArrayDouble = py::array_t<double, py::array::c_style | py::array::forcecast>;
  using pyArrayInt = py::array_t<int, py::array::c_style | py::array::forcecast>;

  m.def(
    "create_tetmeshgeo", [](pyArrayFloat vertices, pyArrayInt elements) -> TetMeshGeo {
      py::buffer_info vtxInfo = vertices.request();
      py::buffer_info tetInfo = elements.request();

      // forcecast already converted the dtypes; only the layout is checked.
      if (vtxInfo.ndim != (py::ssize_t)1 || vtxInfo.size % 3 != 0)
        throw py::value_error("Expected a flat vertex array whose length is a multiple of 3");

      if (tetInfo.ndim != (py::ssize_t)1 || tetInfo.size % 4 != 0)
        throw py::value_error("Expected a flat tet array whose length is a multiple of 4");

      Eigen::VectorXd vertexPosDouble = Eigen::Map<const Eigen::VectorXf>((float *)vtxInfo.ptr, vtxInfo.size).cast<double>();
      Eigen::VectorXi tets = Eigen::Map<const Eigen::VectorXi>((int *)tetInfo.ptr, tetInfo.size);

      pgoTetMeshGeoStructHandle tetmesh = pgo_create_tetmeshgeo((int)vertexPosDouble.size() / 3, vertexPosDouble.data(), (int)tets.size() / 4, tets.data());
      return TetMeshGeo(tetmesh);
    });

  m.def(
    "create_tetmeshgeo_from_file", [](const std::string &filename) -> TetMeshGeo {
      pgoTetMeshGeoStructHandle tetmesh = pgo_create_tetmeshgeo_from_file(const_cast<char *>(filename.c_str()));
      if (tetmesh == nullptr)
        throw std::runtime_error("Failed to load a tet mesh from " + filename);
      return TetMeshGeo(tetmesh);
    });

  m.def("tetmeshgeo_get_num_vertices", [](const TetMeshGeo &m) -> int {
    return pgo_tetmeshgeo_get_num_vertices(requireHandle(m.handle, "TetMeshGeo"));
  });

  m.def("tetmeshgeo_get_num_tets", [](const TetMeshGeo &m) -> int {
    return pgo_tetmeshgeo_get_num_tets(requireHandle(m.handle, "TetMeshGeo"));
  });

  m.def("tetmeshgeo_get_vertices", [](const TetMeshGeo &m) -> py::array_t<float> {
    pgoTetMeshGeoStructHandle handle = requireHandle(m.handle, "TetMeshGeo");
    Eigen::VectorXd vtx(pgo_tetmeshgeo_get_num_vertices(handle) * 3);
    pgo_tetmeshgeo_get_vertices(handle, vtx.data());

    auto ret = py::array_t<float>(vtx.size());
    py::buffer_info binfo = ret.request();
    (Eigen::Map<Eigen::VectorXf>((float *)binfo.ptr, vtx.size())) = vtx.cast<float>();
    return ret;
  });

  m.def("tetmeshgeo_get_tets", [](const TetMeshGeo &m) -> py::array_t<int> {
    pgoTetMeshGeoStructHandle handle = requireHandle(m.handle, "TetMeshGeo");
    auto ret = py::array_t<int>(pgo_tetmeshgeo_get_num_tets(handle) * 4);
    py::buffer_info binfo = ret.request();

    pgo_tetmeshgeo_get_tets(handle, (int *)binfo.ptr);

    return ret;
  });

  m.def("destroy_tetmeshgeo", [](TetMeshGeo &tetmesh) {
    destroyHandle(tetmesh, pgo_destroy_tetmeshgeo);
  });

  m.def("create_tetmesh", [](pyArrayFloat vertices, pyArrayInt elements, float E, float nu, float density) -> TetMesh {
    py::buffer_info vtxInfo = vertices.request();
    py::buffer_info tetInfo = elements.request();

    // forcecast already converted the dtypes; only the layout is checked.
    if (vtxInfo.ndim != (py::ssize_t)1 || vtxInfo.size % 3 != 0)
      throw py::value_error("Expected a flat vertex array whose length is a multiple of 3");

    if (tetInfo.ndim != (py::ssize_t)1 || tetInfo.size % 4 != 0)
      throw py::value_error("Expected a flat tet array whose length is a multiple of 4");

    Eigen::VectorXd vertexPosDouble = Eigen::Map<const Eigen::VectorXf>((float *)vtxInfo.ptr, vtxInfo.size).cast<double>();
    Eigen::VectorXi tets = Eigen::Map<const Eigen::VectorXi>((int *)tetInfo.ptr, tetInfo.size);

    pgoTetMeshStructHandle tetmesh = pgo_create_tetmesh((int)vertexPosDouble.size() / 3, vertexPosDouble.data(), (int)tets.size() / 4, tets.data(), (double)E, (double)nu, (double)density);
    if (tetmesh == nullptr)
      throw std::runtime_error("Failed to create a tet mesh");
    return TetMesh(tetmesh);
  });

  m.def("create_tetmesh_from_file", [](const std::string &tetmeshFilename) -> TetMesh {
    pgoTetMeshStructHandle tetmesh = pgo_create_tetmesh_from_file(const_cast<char *>(tetmeshFilename.c_str()));
    if (tetmesh == nullptr)
      throw std::runtime_error("Failed to load a tet mesh from " + tetmeshFilename);
    return TetMesh(tetmesh);
  });

  m.def("destroy_tetmesh", [](TetMesh &tetmesh) {
    destroyHandle(tetmesh, pgo_destroy_tetmesh);
  });

  m.def("save_tetmesh_to_file", [](const TetMesh &tetmesh, const std::string &tetmeshFilename) {
    if (pgo_save_tetmesh_to_file(requireHandle(tetmesh.handle, "TetMesh"), tetmeshFilename.c_str()) != 0)
      throw std::runtime_error("Failed to save the tet mesh to " + tetmeshFilename);
  });

  m.def("get_tetmesh_vertex_positions", [](const TetMesh &tetmesh) -> py::array_t<float> {
    pgoTetMeshStructHandle handle = requireHandle(tetmesh.handle, "TetMesh");
    int nVertices = pgo_tetmesh_get_num_vertices(handle);
    Eigen::VectorXd vertices(nVertices * 3);
    pgo_tetmesh_get_vertices(handle, vertices.data());
    auto ret = py::array_t<float>(nVertices * 3);
    py::buffer_info binfo = ret.request();
    (Eigen::Map<Eigen::VectorXf>((float *)binfo.ptr, nVertices * 3)) = vertices.cast<float>();
    ret.resize({ nVertices, 3 });
    return ret;
  });

  m.def("get_tetmesh_element_indices", [](const TetMesh &tetmesh) -> py::array_t<int> {
    pgoTetMeshStructHandle handle = requireHandle(tetmesh.handle, "TetMesh");
    int nElements = pgo_tetmesh_get_num_tets(handle);
    Eigen::VectorXi elements(nElements * 4);
    pgo_tetmesh_get_elements(handle, elements.data());
    auto ret = py::array_t<int>(nElements * 4);
    py::buffer_info binfo = ret.request();
    (Eigen::Map<Eigen::VectorXi>((int *)binfo.ptr, nElements * 4)) = elements.cast<int>();
    ret.resize({ nElements, 4 });
    return ret;
  });

  m.def("update_tetmesh_vertices", [](const TetMesh &tetmesh, pyArrayFloat vtxNew) -> TetMesh {
    requireHandle(tetmesh.handle, "TetMesh");

    // Read the caller's array without reshaping it.
    py::buffer_info vtxInfo = vtxNew.request();
    if (vtxInfo.ndim != (py::ssize_t)2 || vtxInfo.shape[1] != 3)
      throw py::value_error("Expected a vertex array with shape (num_vertices, 3)");

    // pgo_tetmesh_update_vertices reads one position per mesh vertex.
    const int numVertices = pgo_tetmesh_get_num_vertices(tetmesh.handle);
    if (vtxInfo.shape[0] != (py::ssize_t)numVertices)
      throw py::value_error("Vertex array row count does not match the tetmesh");

    const float *vertices = static_cast<const float *>(vtxInfo.ptr);
    std::vector<double> verticesDouble(static_cast<size_t>(numVertices) * 3);
    for (size_t i = 0; i < verticesDouble.size(); ++i)
      verticesDouble[i] = static_cast<double>(vertices[i]);

    pgoTetMeshStructHandle tetmeshNewHandle = pgo_tetmesh_update_vertices(tetmesh.handle, verticesDouble.data());
    if (tetmeshNewHandle == nullptr)
      throw std::runtime_error("Failed to update tetmesh vertices");

    return TetMesh(tetmeshNewHandle);
  });

  m.def(
    "create_element_laplacian_matrix", [](const TetMeshGeo &tetmesh, int face_neighbor, int n_repreat, int scale) -> SparseMatrix {
      pgoSparseMatrixStructHandle mat = pgo_create_tet_laplacian_matrix(requireHandle(tetmesh.handle, "TetMeshGeo"), face_neighbor, n_repreat, scale);
      return SparseMatrix(mat);
    });

  m.def(
    "create_tet_biharmonic_gradient_matrix", [](const TetMeshGeo &tetmesh, int face_neighbor, int scale) -> SparseMatrix {
      pgoSparseMatrixStructHandle mat = pgo_create_tet_biharmonic_gradient_matrix(requireHandle(tetmesh.handle, "TetMeshGeo"), face_neighbor, scale);
      return SparseMatrix(mat);
    });

  m.def(
    "conjugate_mv", [](const SparseMatrix &m, pyArrayFloat v) -> double {
      pgoSparseMatrixStructHandle mat = requireHandle(m.handle, "SparseMatrix");
      py::buffer_info binfo = v.request();

      // The C API reads one entry per matrix row.
      const int64_t numRows = pgo_sparse_matrix_get_num_rows(mat);
      const int64_t numCols = pgo_sparse_matrix_get_num_cols(mat);
      if (numRows != numCols)
        throw py::value_error("conjugate_mv needs a square matrix; this one is " + std::to_string(numRows) + " x " + std::to_string(numCols));
      if (binfo.ndim != (py::ssize_t)1 || binfo.size != (py::ssize_t)numRows)
        throw py::value_error("Expected a flat vector of length " + std::to_string(numRows));

      Eigen::VectorXd vd = (Eigen::Map<Eigen::VectorXf>((float *)binfo.ptr, binfo.size)).cast<double>();

      double ret = pgo_conjugate_mv(mat, vd.data());
      return ret;
    });

  // m.def(
  //   "sp_mv", [](SparseMatrix m, pyArrayFloat v) -> py::array_t<float> {
  //     py::buffer_info binfo = v.request();
  //     Eigen::VectorXd vd = (Eigen::Map<Eigen::VectorXf>((float *)binfo.ptr, binfo.size)).cast<double>();

  //     auto ret = py::array_t<float>(binfo.size);
  //     py::buffer_info binfo_out = ret.request();

  //     Eigen::VectorXd voutd;
  //     pgo_sp_mv(m.handle, vd.data(), voutd.data());
  //     return ret;
  //   });

  m.def("sparse_matrix_get_num_entries", [](const SparseMatrix &m) -> int64_t {
    pgoSparseMatrixStructHandle mat = requireHandle(m.handle, "SparseMatrix");
    return pgo_sparse_matrix_get_num_entries(mat);
  });

  m.def("sparse_matrix_get_row_indices", [](const SparseMatrix &m) -> py::array_t<int> {
    pgoSparseMatrixStructHandle mat = requireHandle(m.handle, "SparseMatrix");
    int64_t nonZeros = pgo_sparse_matrix_get_num_entries(mat);
    auto ret = py::array_t<int>(nonZeros);
    py::buffer_info bInfo = ret.request();
    pgo_sparse_matrix_get_row_indices(mat, (int *)bInfo.ptr);
    return ret;
  });

  m.def("sparse_matrix_get_col_indices", [](const SparseMatrix &m) -> py::array_t<int> {
    pgoSparseMatrixStructHandle mat = requireHandle(m.handle, "SparseMatrix");
    int64_t nonZeros = pgo_sparse_matrix_get_num_entries(mat);
    auto ret = py::array_t<int>(nonZeros);
    py::buffer_info bInfo = ret.request();
    pgo_sparse_matrix_get_col_indices(mat, (int *)bInfo.ptr);
    return ret;
  });

  m.def("sparse_matrix_get_values", [](const SparseMatrix &m) -> py::array_t<float> {
    pgoSparseMatrixStructHandle mat = requireHandle(m.handle, "SparseMatrix");
    int64_t nonZeros = pgo_sparse_matrix_get_num_entries(mat);
    auto ret = py::array_t<float>(nonZeros);
    py::buffer_info bInfo = ret.request();
    Eigen::VectorXd values(nonZeros);
    pgo_sparse_matrix_get_values(mat, values.data());
    (Eigen::Map<Eigen::VectorXf>((float *)bInfo.ptr, nonZeros)) = values.cast<float>();
    return ret;
  });

  m.def("destroy_sparse_matrix", [](SparseMatrix &m) {
    destroyHandle(m, pgo_destroy_sparse_matrix);
  });

  m.def("create_tet_gradient_matrix", [](const TetMeshGeo &m) -> SparseMatrix {
    return SparseMatrix(pgo_create_tet_gradient_matrix(requireHandle(m.handle, "TetMeshGeo")));
  });

  m.def("create_tet_gradient_per_element_matrix", [](const TetMeshGeo &m) -> py::array_t<float> {
    pgoTetMeshGeoStructHandle handle = requireHandle(m.handle, "TetMeshGeo");
    int nTets = pgo_tetmeshgeo_get_num_tets(handle);
    Eigen::VectorXd v(nTets * 9 * 12);
    pgo_create_tet_gradient_per_element_matrix(handle, v.data());

    auto ret = py::array_t<float>({ nTets, 12, 9 });
    py::buffer_info bInfo = ret.request();
    (Eigen::Map<Eigen::VectorXf>((float *)bInfo.ptr, v.size())) = v.cast<float>();

    return ret;
  });

  m.def("create_smooth_rs_energy", [](const TetMeshGeo &tetmesh, double coeffR, double coeffS) -> SmoothRSEnergy {
    pgoTetMeshGeoStructHandle meshHandle = requireHandle(tetmesh.handle, "TetMeshGeo");
    // the energy keeps its own copy of the mesh, so the mesh may be destroyed first
    pgoSmoothRSEnergyStructHandle h = pgo_create_smooth_rs_energy(meshHandle, coeffR, coeffS);
    if (h == nullptr)
      throw std::runtime_error("Failed to create a SmoothRSEnergy (libpgo was built without MKL)");
    return SmoothRSEnergy(h, pgo_tetmeshgeo_get_num_vertices(meshHandle) * 3);
  });

  m.def("destroy_smooth_rs_energy", [](SmoothRSEnergy &energy) {
    destroyHandle(energy, pgo_destroy_smooth_rs_energy);
  });

  // x: positions of all mesh vertices, a 1-D array of 3 x #vertices numbers
  // (any layout or numeric dtype; it is converted to contiguous float64)
  auto requireEnergyInput = [](const SmoothRSEnergy &energy, const pyArrayDouble &x) -> const double * {
    requireHandle(energy.handle, "SmoothRSEnergy");
    if (x.ndim() != 1 || x.size() != (py::ssize_t)energy.numDOFs)
      throw py::value_error("Expected a 1-D x array of " + std::to_string(energy.numDOFs) + " values (3 per mesh vertex)");
    return x.data();
  };

  m.def("smooth_rs_energy_func", [requireEnergyInput](const SmoothRSEnergy &energy, pyArrayDouble x) -> double {
    const double *xData = requireEnergyInput(energy, x);
    return pgo_smooth_rs_energy_func(energy.handle, const_cast<double *>(xData));
  });

  m.def("smooth_rs_energy_grad", [requireEnergyInput](const SmoothRSEnergy &energy, pyArrayDouble x) -> py::array_t<float> {
    const double *xData = requireEnergyInput(energy, x);

    Eigen::VectorXd gradDouble = Eigen::VectorXd::Zero(energy.numDOFs);
    pgo_smooth_rs_energy_grad(energy.handle, const_cast<double *>(xData), gradDouble.data());

    auto grad = py::array_t<float>(energy.numDOFs);
    py::buffer_info gradInfo = grad.request();
    (Eigen::Map<Eigen::VectorXf>((float *)gradInfo.ptr, gradInfo.size)) = gradDouble.cast<float>();

    return grad;
  });

  m.def(
    "create_trimeshgeo", [](pyArrayFloat vertices, pyArrayInt triangles) -> TriMeshGeo {
      py::buffer_info vtxInfo = vertices.request();
      py::buffer_info triInfo = triangles.request();

      // forcecast already converted the dtypes; only the layout is checked.
      if (vtxInfo.ndim != (py::ssize_t)1 || vtxInfo.size % 3 != 0)
        throw py::value_error("Expected a flat vertex array whose length is a multiple of 3");

      if (triInfo.ndim != (py::ssize_t)1 || triInfo.size % 3 != 0)
        throw py::value_error("Expected a flat triangle array whose length is a multiple of 3");

      Eigen::VectorXd vertexPosDouble = Eigen::Map<const Eigen::VectorXf>((float *)vtxInfo.ptr, vtxInfo.size).cast<double>();
      Eigen::VectorXi tris = Eigen::Map<const Eigen::VectorXi>((int *)triInfo.ptr, triInfo.size);

      pgoTriMeshGeoStructHandle trimesh = pgo_create_trimeshgeo((int)vertexPosDouble.size() / 3, vertexPosDouble.data(), (int)tris.size() / 3, tris.data());
      return TriMeshGeo(trimesh);
    });

  m.def("trimeshgeo_get_num_vertices", [](const TriMeshGeo &m) -> int {
    return pgo_trimeshgeo_get_num_vertices(requireHandle(m.handle, "TriMeshGeo"));
  });

  m.def("trimeshgeo_get_num_triangles", [](const TriMeshGeo &m) -> int {
    return pgo_trimeshgeo_get_num_triangles(requireHandle(m.handle, "TriMeshGeo"));
  });

  m.def("trimeshgeo_get_vertices", [](const TriMeshGeo &m) -> py::array_t<float> {
    pgoTriMeshGeoStructHandle handle = requireHandle(m.handle, "TriMeshGeo");
    Eigen::VectorXd vtx(pgo_trimeshgeo_get_num_vertices(handle) * 3);
    pgo_trimeshgeo_get_vertices(handle, vtx.data());

    auto ret = py::array_t<float>(vtx.size());
    py::buffer_info binfo = ret.request();
    (Eigen::Map<Eigen::VectorXf>((float *)binfo.ptr, vtx.size())) = vtx.cast<float>();
    return ret;
  });

  m.def("trimeshgeo_get_triangles", [](const TriMeshGeo &m) -> py::array_t<int> {
    pgoTriMeshGeoStructHandle handle = requireHandle(m.handle, "TriMeshGeo");
    auto ret = py::array_t<int>(pgo_trimeshgeo_get_num_triangles(handle) * 3);
    py::buffer_info binfo = ret.request();

    pgo_trimeshgeo_get_triangles(handle, (int *)binfo.ptr);

    return ret;
  });

  m.def("destroy_trimeshgeo", [](TriMeshGeo &m) {
    destroyHandle(m, pgo_destroy_trimeshgeo);
  });

  m.def("mesh_segmentation", [](const TriMeshGeo &m, int nSegs) -> py::array_t<int> {
    pgoTriMeshGeoStructHandle handle = requireHandle(m.handle, "TriMeshGeo");
    auto ret = py::array_t<int>(pgo_trimeshgeo_get_num_triangles(handle));
    py::buffer_info binfo = ret.request();

    if (pgo_mesh_segmentation(handle, nSegs, (int *)binfo.ptr) != 0)
      throw std::runtime_error("Mesh segmentation is not implemented");

    return ret;
  });

  m.def("mesh_isotropic_remeshing", [](const TriMeshGeo &m, double targetEdgeLength, int nIter, double angleThreshold) -> TriMeshGeo {
    pgoTriMeshGeoStructHandle remeshed = pgo_mesh_isotropic_remeshing(requireHandle(m.handle, "TriMeshGeo"), targetEdgeLength, nIter, angleThreshold);
    if (remeshed == nullptr)
      throw std::runtime_error("Isotropic remeshing is unavailable (libpgo was built without CGAL)");
    return TriMeshGeo(remeshed);
  });

  m.def("trimesh_closest_distances", [](const TriMeshGeo &m, pyArrayFloat queryPt) -> py::array_t<float> {
    requireHandle(m.handle, "TriMeshGeo");
    py::buffer_info quertPtInfo = queryPt.request();
    if (quertPtInfo.ndim != (py::ssize_t)1 || quertPtInfo.format != py::format_descriptor<float>::format()) {
      std::cerr << "Wrong vertex type:" << quertPtInfo.ndim << ',' << quertPtInfo.format << std::endl;
      return py::array_t<float>();
    }

    auto ret = py::array_t<float>(quertPtInfo.size / 3);

    Eigen::VectorXd queryPtDouble = Eigen::Map<const Eigen::VectorXf>((float *)quertPtInfo.ptr, quertPtInfo.size).cast<double>();
    Eigen::VectorXd queryDist(quertPtInfo.size / 3);
    pgo_trimesh_closest_distances(m.handle, (int)quertPtInfo.size / 3, queryPtDouble.data(), queryDist.data(), nullptr);

    py::buffer_info binfo = ret.request();
    (Eigen::Map<Eigen::VectorXf>((float *)binfo.ptr, binfo.size)) = queryDist.cast<float>();

    return ret;
  });

  m.def("tetmesh_barycentric_weights", [](const TetMeshGeo &m, pyArrayFloat queryPt) -> std::tuple<py::array_t<float>, py::array_t<int>> {
    requireHandle(m.handle, "TetMeshGeo");
    py::buffer_info quertPtInfo = queryPt.request();
    if (quertPtInfo.ndim != (py::ssize_t)1 || quertPtInfo.format != py::format_descriptor<float>::format()) {
      std::cerr << "Wrong vertex type:" << quertPtInfo.ndim << ',' << quertPtInfo.format << std::endl;
      return std::tuple<py::array_t<float>, py::array_t<int>>();
    }

    auto ret_w = py::array_t<float>(quertPtInfo.size / 3 * 4);
    auto ret_i = py::array_t<int>(quertPtInfo.size / 3);

    py::buffer_info winfo = ret_w.request();
    py::buffer_info iinfo = ret_i.request();

    Eigen::VectorXd queryPtDouble = Eigen::Map<const Eigen::VectorXf>((float *)quertPtInfo.ptr, quertPtInfo.size).cast<double>();
    Eigen::VectorXd queryW(quertPtInfo.size / 3 * 4);

    pgo_tetmesh_barycentric_weights(m.handle, (int)quertPtInfo.size / 3, queryPtDouble.data(), queryW.data(), (int *)iinfo.ptr);

    (Eigen::Map<Eigen::VectorXf>((float *)winfo.ptr, winfo.size)) = queryW.cast<float>();

    return std::make_tuple(ret_w, ret_i);
  });

  m.def(
    "run_sim_from_config", [](const std::string &filename) -> int {
      return pgo_run_sim_from_config(filename.c_str());
    });

  m.def(
    "convert_animation_to_abc", [](const std::string &configFilename, const std::string &outputFolder) -> int {
      return pgo_convert_animation_to_abc(configFilename.c_str(), outputFolder.c_str());
    });

  m.def("debug", []() {
    std::cout << "Test!!!" << std::endl;
  });

#ifdef VERSION_INFO
  m.attr("__version__") = MACRO_STRINGIFY(VERSION_INFO);
#else
  m.attr("__version__") = "dev";
#endif
}
