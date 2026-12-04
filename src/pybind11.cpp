#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include <pybind11/eigen.h>
namespace py = pybind11;

#include <cstdint>
#include <limits>
#include <vector>
#include <algorithm>

#include "tinymesh/tinymesh.h"
using namespace tinymesh;

// type caster: Matrix <-> NumPy-array
namespace pybind11::detail {

template <typename Float, int Dims>
    requires(std::is_floating_point_v<Float> && Dims > 0)
struct type_caster<Vec<Float, Dims>> {
public:
    using Type = Vec<Float, Dims>;
    PYBIND11_TYPE_CASTER(Type, _("Vec<Float, Dims>"));

    // Conversion part 1 (Python -> C++)
    bool load(py::handle src, bool convert) {
        if (!convert && !py::array_t<Float>::check_(src)) return false;

        auto buf = py::array_t<Float, py::array::c_style | py::array::forcecast>::ensure(src);
        if (!buf) return false;

        auto dims = buf.ndim();
        if (dims != 1) return false;
        auto elems = buf.shape()[0];
        if (elems != Dims) return false;

        value = Vec<Float, Dims>();
        const Float *ptr = buf.data();
        for (int d = 0; d < Dims; d++) {
            value[d] = ptr[d];
        }

        return true;
    }

    // Conversion part 2 (C++ -> Python)
    static py::handle cast(const Vec<Float, Dims> &src, py::return_value_policy policy, py::handle parent) {
        std::vector<size_t> shape(1, Dims);
        std::vector<size_t> strides(1, sizeof(Float));
        py::array a(std::move(shape), std::move(strides), (Float *)&src);
        return a.release();
    }
};

}  // namespace pybind11::detail

namespace {

template <typename T>
using CArray = py::array_t<T, py::array::c_style | py::array::forcecast>;

py::tuple mesh_to_arrays(const Mesh &mesh) {
    const auto vertices = mesh.getVertices();
    const auto indices = mesh.getVertexIndices();
    constexpr py::ssize_t dim = 3;
    const auto n = static_cast<py::ssize_t>(vertices.size());
    const auto f = static_cast<py::ssize_t>(indices.size() / 3);

    py::array_t<double> xyz(py::array::ShapeContainer{ n, dim });
    py::array_t<uint32_t> triangles(py::array::ShapeContainer{ f, dim });

    auto *dst = xyz.mutable_data();
    for (const auto &v : vertices) {
        *dst++ = v.x();
        *dst++ = v.y();
        *dst++ = v.z();
    }

    std::copy(indices.begin(), indices.end(), triangles.mutable_data());
    return py::make_tuple(xyz, triangles);
}

Mesh mesh_from_arrays(const CArray<double> &xyz, const py::object &triangleInput) {
    const auto triangles = py::array::ensure(triangleInput);
    if (xyz.ndim() != 2 || xyz.shape(1) != 3 || !triangles || triangles.ndim() != 2 || triangles.shape(1) != 3) {
        throw py::value_error("Expected vertices (N, 3) and triangles (F, 3)");
    }

    const char kind = triangles.dtype().kind();
    if (kind != 'i' && kind != 'u') {
        throw py::type_error("Triangle indices must be integers");
    }
    const auto ids = CArray<std::uint64_t>::ensure(triangles);
    if (!ids) {
        throw py::type_error("Could not read triangle indices");
    }

    const auto n = xyz.shape(0);
    std::vector<Vec3> vertices(n);
    const auto *p = xyz.data();
    for (py::ssize_t i = 0; i < n; ++i, p += 3) {
        vertices[i] = Vec3(p[0], p[1], p[2]);
    }

    std::vector<std::uint32_t> indices;
    indices.reserve(ids.size());
    for (py::ssize_t i = 0; i < ids.size(); ++i) {
        const auto id = ids.data()[i];
        if (id >= static_cast<std::uint64_t>(n) || id > std::numeric_limits<std::uint32_t>::max()) {
            throw py::value_error("Triangle index out of range");
        }
        indices.push_back(static_cast<std::uint32_t>(id));
    }
    return Mesh(vertices, indices);
}

std::string as_filename(const py::object &filename) {
    return py::module_::import("os").attr("fspath")(filename).cast<std::string>();
}

}  // anonymous namespace

PYBIND11_MODULE(_core, m) {
    py::class_<Mesh>(m, "Mesh")
        .def(py::init<>())
        .def(py::init([](const py::object &filename) { return Mesh(as_filename(filename)); }))
        .def(py::init<const std::vector<Vec3> &, const std::vector<uint32_t> &>())
        .def("clone", &Mesh::clone, py::return_value_policy::move)
        .def(
            "load", [](Mesh &mesh, const py::object &filename) { return mesh.load(as_filename(filename)); },
            "Load a mesh from a file", py::arg("filename"))
        .def(
            "save", [](const Mesh &mesh, const py::object &filename) { return mesh.save(as_filename(filename)); },
            "Save a mesh to a file", py::arg("filename"))
        .def("vertex", py::overload_cast<std::size_t>(&Mesh::vertex), py::return_value_policy::reference_internal)
        .def("face", py::overload_cast<std::size_t>(&Mesh::face), py::return_value_policy::reference_internal)
        .def("get_vertices", &Mesh::getVertices)
        .def("get_vertex_indices", &Mesh::getVertexIndices)
        .def("num_vertices", &Mesh::numVertices)
        .def("num_edges", &Mesh::numEdges)
        .def("num_halfedges", &Mesh::numHalfedges)
        .def("num_faces", &Mesh::numFaces)
        .def("fill_holes", &Mesh::fillHoles, "Fill all holes")
        .def("verify", &Mesh::verify)
        .def_static("from_arrays", &mesh_from_arrays, "Create a mesh from vertex coordinates and triangle indices.",
                    py::arg("vertices"), py::arg("triangles"))
        .def("to_arrays", &mesh_to_arrays, "Return copies of the vertex coordinates and triangle indices.");

    py::class_<Vertex, std::shared_ptr<Vertex>>(m, "Vertex")
        .def(py::init<>())
        .def("pos", &Vertex::pos)
        .def("set_pos", &Vertex::setPos)
        .def("normal", &Vertex::normal)
        .def("K", &Vertex::K)
        .def("H", &Vertex::H)
        .def("is_boundary", &Vertex::isBoundary)
        .def("is_locked", &Vertex::isLocked)
        .def("lock", &Vertex::lock)
        .def("unlock", &Vertex::unlock);

    py::class_<Face, std::shared_ptr<Face>>(m, "Face")
        .def(py::init<>())
        .def("area", &Face::area)
        .def("is_boundary", &Face::isBoundary)
        .def("is_hole", &Face::isHole)
        .def("is_locked", &Face::isLocked);

    /*
     * Metrics 
     */
    m.def("get_hausdorff_distance", &getHausdorffDistance, "Hausdorff distance calculated using sample points",
          py::arg("mesh0"), py::arg("mesh1"));
    m.def("get_per_vertex_shortest_distances", &getPerVertexShortestDistances, "Per-vertex shortest distances",
          py::arg("src"), py::arg("dst"));

    /*
     * Utilities 
     */
    py::enum_<MeshLaplace>(m, "MeshLaplace")
        .value("ADJACENT", MeshLaplace::Adjacent)
        .value("COTANGENT", MeshLaplace::Cotangent)
        .value("BELKIN08", MeshLaplace::Belkin08);

    m.def("get_mesh_laplacian", &getMeshLaplacian, "Laplacian-Beltrami opeartor", py::arg("mesh"), py::arg("type"));
    m.def("get_heat_kernel_signatures", &getHeatKernelSignatures, "Heat kernel signatures", py::arg("L"),
          py::arg("K") = 300, py::arg("n_times") = 100);
    m.def("get_principal_curvatures", &getPrincipalCurvatures, "Principal curvatures", py::arg("mesh"),
          py::arg("smooth_tensors") = false);
    m.def("get_principal_curvatures_with_derivatives", &getPrincipalCurvaturesWithDerivatives,
          "Principal curvatures with derivatives", py::arg("mesh"), py::arg("smooth_tensors") = false);
    m.def("get_feature_line_field", &getFeatureLineField, "Feature line field", py::arg("mesh"),
          py::arg("smooth_tensors") = false);
    m.def("get_feature_line_field_with_flags", getFeatureLineFieldWithFlags,
          "Feature line field with ridge/valley flags", py::arg("mesh"), py::arg("smooth_tensors") = false);

    /*
     * Smoothing 
     */
    m.def("smooth_laplacian", &smoothLaplacian, "Laplacian smoothing", py::arg("mesh"), py::arg("epsilon") = 1.0,
          py::arg("cotangent_weight") = false, py::arg("iterations") = 3);
    m.def("smooth_taubin", &smoothTaubin, "Taubin smoothing", py::arg("mesh"), py::arg("shrink") = 0.5,
          py::arg("inflate") = 0.53, py::arg("iterations") = 3);
    m.def("implicit_fairing", &implicitFairing, "Implicit fairing", py::arg("mesh"), py::arg("epsilon") = 1.0,
          py::arg("iterations") = 1);

    /*
     * Denoising 
     */
    m.def("denoise_normal_gaussian", &denoiseNormalGaussian, "Denoising by normal Gaussian filter", py::arg("mesh"),
          py::arg("sigma") = 0.2, py::arg("iterations") = 3);
    m.def("denoise_normal_bilateral", &denoiseNormalBilateral, "Denoising by normal bilateral filter", py::arg("mesh"),
          py::arg("sigma_c") = 0.2, py::arg("sigma_s") = 0.1, py::arg("iterations") = 3);
    m.def("denoise_l0_smooth", &denoiseL0Smooth, "Denoising by L0 smoothing", py::arg("mesh"), py::arg("alpha") = 0.1,
          py::arg("beta") = 0.001);

    /*
     * Remeshing
     */
    m.def("remesh_triangular", &remeshTriangular, "Triangle remeshing", py::arg("mesh"), py::arg("short_length") = 0.8,
          py::arg("long_length") = 1.333, py::arg("angle_keep_less_than") = 0.0, py::arg("iterations") = 5,
          py::arg("verbose") = false);

    /*
     * Simplification 
     */
    m.def("simplify_qem", &simplifyQEM, "QEM-based simplification", py::arg("mesh"), py::arg("n_triangles"),
          py::arg("n_trials") = 10, py::arg("verbose") = false);

    /*
     * Segmentation 
     */
    m.def("segment_dcharts", &segmentDCharts, "Mesh segmentation by D-Charts", py::arg("mesh"), py::arg("num_seeds"),
          py::arg("maxiters") = 10, py::arg("alpha") = 1.0, py::arg("beta") = 0.7, py::arg("gamma") = 0.5,
          py::arg("f_max") = 0.2);

    /*
     * Hole filling 
     */
    m.def("hole_fill_min_dihedral", &holeFillMinDihedral, "Minimum dihedral angle hole filling", py::arg("mesh"),
          py::arg("face"), py::arg("dihedral_bound") = kPi);
    m.def("hole_fill_advancing_front", &holeFillAdvancingFront, "Advancing front hole filling", py::arg("mesh"),
          py::arg("face"));
    m.def("hole_fill_context_coherent", &holeFillContextCoherent, "Context-based coherent surface completion",
          py::arg("mesh"), py::arg("maxiters") = 200);
}
