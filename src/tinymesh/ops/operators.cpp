#include "ops.h"

#include <vector>

#include "core/debug.h"
#include "core/vertex.h"
#include "core/halfedge.h"
#include "core/constants.h"

namespace tinymesh {

void getMeshLaplacianAdjacent(const Mesh &mesh, EigenSparseMatrix &L) {
    const size_t N = mesh.numVertices();
    std::vector<EigenTriplet> triplets;
    for (size_t i = 0; i < N; i++) {
        const Vertex *v = mesh.vertex(i);
        int degree = 0;
        for (auto it = v->v_begin(); it != v->v_end(); ++it) {
            triplets.emplace_back(i, it->index(), -1.0);
            degree++;
        }
        triplets.emplace_back(i, i, degree);
    }
    L.resize(N, N);
    L.setFromTriplets(triplets.begin(), triplets.end());
}

void getMeshLaplacianCotangent(const Mesh &mesh, EigenSparseMatrix &L) {
    const size_t N = mesh.numVertices();
    std::vector<EigenTriplet> triplets;
    for (size_t i = 0; i < N; i++) {
        const Vertex *v = mesh.vertex(i);
        double sumWgt = 0.0;
        for (auto it = v->he_begin(); it != v->he_end(); ++it) {
            const int j = it->dst()->index();
            const double weight = it->cotWeight();
            triplets.emplace_back(i, j, -weight);
            sumWgt += weight;
        }
        triplets.emplace_back(i, i, sumWgt);
    }
    L.resize(N, N);
    L.setFromTriplets(triplets.begin(), triplets.end());
}

/**
 * Reference:
 * Belkin et al., "Discrete Laplacian Operator on Meshed Surfaces," 2008.
 */
void getMeshLaplacianBelkin08(const Mesh &mesh, EigenSparseMatrix &L) {
    // Compute average edge length
    double avgEdgeLength = mesh.getMeanEdgeLength();

    // Construct sparse matrix
    const size_t N = mesh.numVertices();
    std::vector<EigenTriplet> triplets;
    std::vector<EigenTriplet> areas;
    for (size_t i = 0; i < N; i++) {
        const Vertex *v = mesh.vertex(i);
        double sumWgt = 0.0;
        double area = 0.0;
        for (auto it = v->he_begin(); it != v->he_end(); ++it) {
            // Gaussian weight
            const Vertex *u = it->dst();
            const double h = avgEdgeLength;
            const double norm = length(v->pos() - u->pos());
            const double weight = std::exp(-norm * norm / (4 * h)) / (kFourPi * h);
            const int j = u->index();
            triplets.emplace_back(i, j, -weight);
            sumWgt += weight;
            // Area
            const Vertex *w = it->next()->dst();
            area += length(cross(u->pos() - v->pos(), w->pos() - v->pos())) / 6.0;
        }
        triplets.emplace_back(i, i, sumWgt);
        areas.emplace_back(i, i, area);
    }
    EigenSparseMatrix W(N, N);
    W.setFromTriplets(triplets.begin(), triplets.end());
    L = W;

    // EigenSparseMatrix A(N, N);
    // A.setFromTriplets(areas.begin(), areas.end());
    // L = A * W;
}

EigenSparseMatrix getMeshLaplacian(const Mesh &mesh, MeshLaplace type) {
    EigenSparseMatrix L;
    if (type == MeshLaplace::Adjacent) {
        getMeshLaplacianAdjacent(mesh, L);
    } else if (type == MeshLaplace::Cotangent) {
        getMeshLaplacianCotangent(mesh, L);
    } else if (type == MeshLaplace::Belkin08) {
        getMeshLaplacianBelkin08(mesh, L);
    } else {
        Error("Unknown mesh Laplacian type specified: {}", (int)type);
    }
    return L;
}

}  // namespace tinymesh
