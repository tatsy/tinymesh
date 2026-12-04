#ifdef _MSC_VER
#pragma once
#endif

#ifndef TINYMESH_MESH_H
#define TINYMESH_MESH_H

#include <string>
#include <vector>
#include <set>
#include <memory>
#include <optional>
#include <unordered_set>
#include <unordered_map>

#include "core/api.h"
#include "core/vec.h"
#include "core/utils.h"
#include "core/debug.h"
#include "core/constants.h"

namespace tinymesh {

/**
 * "Mesh" is a class for halfedge data structure for polygonal mesh.
 */
class TINYMESH_API Mesh {
public:
    // Public methods
    Mesh();
    explicit Mesh(const std::string &filename);
    Mesh(const std::vector<Vec3> &vertices, const std::vector<uint32_t> &indices);

    Mesh(const Mesh &) = delete;
    Mesh &operator=(const Mesh &) = delete;

    Mesh(Mesh &&) noexcept = default;
    Mesh &operator=(Mesh &&) noexcept = default;

    void load(const std::string &filename);
    void save(const std::string &filename) const;
    void construct(const std::vector<Vec3> &vertices, const std::vector<uint32_t> &indices);
    Mesh clone() const;

    std::vector<Vec3> getVertices() const;
    std::vector<uint32_t> getVertexIndices() const;

    bool flipHE(Halfedge *he);
    bool splitHE(Halfedge *he);
    std::optional<Vertex *> collapseHE(Halfedge *he, std::optional<Vec3> targetPos = std::nullopt);
    bool collapseFace(Face *f);
    void fillHoles();

    double getMeanEdgeLength() const;
    double getMeanDihedralAngle() const;
    double getMeanFaceArea() const;

    bool verify() const;

    const Vertex *vertex(std::size_t i) const {
        Assertion(i < vertices_.size(), "Vertex index out of bounds!");
        return vertices_[i].get();
    }

    Vertex *vertex(std::size_t i) {
        return const_cast<Vertex *>(std::as_const(*this).vertex(i));
    }

    const Halfedge *halfedge(std::size_t i) const {
        Assertion(i < halfedges_.size(), "Halfedge index out of bounds!");
        return halfedges_[i].get();
    }

    Halfedge *halfedge(std::size_t i) {
        return const_cast<Halfedge *>(std::as_const(*this).halfedge(i));
    }

    const Face *face(std::size_t i) const {
        Assertion(i < faces_.size(), "Face index out of bounds!");
        return faces_[i].get();
    }

    Face *face(std::size_t i) {
        return const_cast<Face *>(std::as_const(*this).face(i));
    }

    std::size_t numVertices() const;
    std::size_t numEdges() const;
    std::size_t numHalfedges() const;
    std::size_t numFaces() const;

private:
    // Private methods
    void loadOBJ(const std::string &filename);
    void loadPLY(const std::string &filename);
    void saveOBJ(const std::string &filename) const;
    void savePLY(const std::string &filename) const;

    void construct();

    Vertex *addVertex(std::shared_ptr<Vertex> v);
    Halfedge *addHalfedge(std::shared_ptr<Halfedge> he);
    Face *addFace(std::shared_ptr<Face> f);
    void removeVertex(Vertex *v);
    void removeHalfedge(Halfedge *he);
    void removeFace(Face *f);

    void triangulate(Face *f);
    bool verifyVertex(Vertex *v) const;

    // ----- Mesh completion methods (in completion.cpp) -----

    //! This method adds a new triangle using vertices specified with "boundary" and indices in the list.
    Face *addNewTriangle(const std::vector<Vertex *> &boundary, const std::tuple<uint32_t, uint32_t, uint32_t> &tri,
                         std::unordered_map<IndexPair, Halfedge *, IndexPairHash> &pair2he,
                         std::unordered_map<Halfedge *, IndexPair> &he2pair);
    void holeFillMinDihedral_(Face *face, double dihedralBound = kPi);
    void holeFillAdvancingFront_(Face *face);

    // Private parameters
    std::vector<std::shared_ptr<Vertex>> vertices_;
    std::vector<std::shared_ptr<Halfedge>> halfedges_;
    std::vector<std::shared_ptr<Face>> faces_;
    std::vector<uint32_t> indices_;

    // Friend methods
    friend TINYMESH_API void holeFillMinDihedral(Mesh &mesh, Face *face, double dihedralBound);
    friend TINYMESH_API void holeFillAdvancingFront(Mesh &mesh, Face *face);
};

}  // namespace tinymesh

#endif  // TINYMESH_MESH_H
