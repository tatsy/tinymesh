#include "ops.h"

#include <span>
#include <queue>
#include <tuple>
#include <vector>
#include <random>

#include <Eigen/Eigenvalues>

#include "tinymesh/core/mesh.h"
#include "tinymesh/core/face.h"
#include "tinymesh/core/halfedge.h"

namespace tinymesh {

namespace {

using Candidate = std::pair<double, int>;  // cost, faceId

struct FaceSample {
    Vec3 normal = Vec3(0.0, 0.0, 0.0);
    double area = 0.0;
};

struct DChartProxy {
    Vec3 axis;
    double cosTheta;

    double fitError(const Vec3 &normal) const {
        const double residual = dot(axis, normal) - cosTheta;
        return residual * residual;
    }
};

struct DChartState {
    uint32_t seedFace = 0;
    double area = 0.0;
    std::vector<uint32_t> faceIds;
    DChartProxy proxy;
    std::priority_queue<Candidate, std::vector<Candidate>, std::greater<Candidate>> que;
};

/**
 * Calculate the cost in Eq.(3)
 */
DChartProxy fitProxy(std::span<const FaceSample> samples, std::span<const uint32_t> faceIds) {
    Vec3 mean = Vec3(0.0, 0.0, 0.0);
    double area = 0.0;
    for (const uint32_t id : faceIds) {
        mean += samples[id].area * samples[id].normal;
        area += samples[id].area;
    }

    if (area <= 0.0) {
        throw std::invalid_argument("Every D-Chart needs positive surface area!");
    }
    mean /= area;

    EigenMatrix3 covariance = EigenMatrix3::Zero();
    for (const uint32_t id : faceIds) {
        const Vec3 delta = samples[id].normal - mean;
        const EigenVector3 d(delta.x(), delta.y(), delta.z());
        covariance += (samples[id].area / area) * (d * d.transpose());
    }

    // Choose the plane normal if all face samples have identical normals
    if (covariance.trace() <= 1.0e-20) {
        const Vec3 axis = normalize(mean);
        return { .axis = axis, .cosTheta = dot(axis, mean) };
    }

    const Eigen::SelfAdjointEigenSolver<EigenMatrix3> solver(covariance);
    if (solver.info() != Eigen::Success) {
        throw std::runtime_error("D-chart proxy eigensolver failed");
    }

    const EigenVector3 a = solver.eigenvectors().col(0);
    const Vec3 axis(a(0), a(1), a(2));

    return { .axis = axis, .cosTheta = dot(axis, mean) };
}

std::tuple<double, double, double> computeCost(Mesh &mesh, const DChartState &chart,
                                               std::span<const FaceSample> samples, std::span<const int> faceLabels,
                                               const uint32_t chartId, const uint32_t faceId) {
    // Fit cost
    const auto costF = chart.proxy.fitError(samples[faceId].normal);

    // Compactness cost
    double costC = -1.0;
    std::vector<double> dist(samples.size(), std::numeric_limits<double>::max());
    using node_t = std::pair<double, uint32_t>;
    std::priority_queue<node_t, std::vector<node_t>, std::greater<node_t>> que;
    que.emplace(0.0, chart.seedFace);
    dist[chart.seedFace] = 0.0;
    while (!que.empty()) {
        const auto [cost, current] = que.top();
        que.pop();

        if (cost >= dist[current]) {
            continue;
        }

        if (current == faceId) {
            costC = cost * cost * kPi;
            break;
        }

        const Face *f = mesh.face(current);
        for (auto he_it = f->he_begin(); he_it != f->he_end(); ++he_it) {
            const Face *neighbor = he_it->rev()->face();
            if (neighbor->isHole()) {
                continue;
            }

            const auto next = static_cast<uint32_t>(neighbor->index());
            if (next != faceId && faceLabels[next] != chartId) {
                continue;
            }

            const Vec3 c0 = f->centroid();
            const Vec3 c1 = neighbor->centroid();
            const double newCost = cost + length(c1 - c0);

            if (newCost < dist[next]) {
                dist[next] = newCost;
                que.emplace(newCost, next);
            }
        }
    }

    if (costC < 0.0) {
        throw std::runtime_error("Candidate face is not reachable from the seed!");
    }

    // Boundary cost
    const Face *f = mesh.face(faceId);
    double l_inner = 0.0;
    double l_outer = 0.0;
    for (auto he_it = f->he_begin(); he_it != f->he_end(); ++he_it) {
        const Face *neighbor = he_it->rev()->face();

        const auto next = static_cast<uint32_t>(neighbor->index());
        if (faceLabels[next] == chartId && !neighbor->isHole()) {
            l_inner += he_it->length();
        } else {
            l_outer += he_it->length();
        }
    }
    const double costP = l_outer / l_inner;

    return { costF, costC, costP };
}

}  // anonymous namespace

std::vector<int> meshSegmentDCharts(Mesh &mesh, int numSeeds, int maxIterations, double alpha, double beta,
                                    double gamma, double Fmax) {
    // 1. Select initial seeds
    const int numFaces = mesh.numFaces();
    std::vector<int> faceIds(numFaces);
    std::iota(faceIds.begin(), faceIds.end(), 0);

    std::random_device rd;
    std::mt19937 rng(rd());
    std::shuffle(faceIds.begin(), faceIds.end(), rng);

    std::vector<DChartState> charts(numSeeds);
    int seedCount = 0;
    for (int i = 0; i < numFaces; ++i) {
        if (mesh.face(faceIds[i])->isHole()) {
            continue;
        }

        charts[seedCount].seedFace = faceIds[i];
        charts[seedCount].faceIds = { charts[seedCount].seedFace };
        seedCount++;
        if (seedCount >= numSeeds) {
            break;
        }
    }

    std::vector<FaceSample> samples(numFaces);
    for (int i = 0; i < numFaces; ++i) {
        const Face *f = mesh.face(i);
        samples[i].normal = f->normal();
        samples[i].area = f->area();
    }

    for (int i = 0; i < numSeeds; ++i) {
        charts[i].proxy = fitProxy(samples, charts[i].faceIds);
    }

    std::vector<int> faceLabels(numFaces, -1);

    const auto enqueue = [&](const uint32_t chartId, const uint32_t faceId) {
        auto &chart = charts[chartId];
        const auto [costF, costC, costP] = computeCost(mesh, chart, samples, faceLabels, chartId, faceId);
        const double cost = std::pow(costF, alpha) * std::pow(costC, beta) * std::pow(costP, gamma);

        if (costF >= Fmax) {
            return;
        }

        chart.que.emplace(cost, faceId);
    };

    // 2. Chart growing
    for (int iter = 0; iter < maxIterations; ++iter) {
        std::fill(faceLabels.begin(), faceLabels.end(), -1);

        for (int c = 0; c < numSeeds; ++c) {
            auto &chart = charts[c];
            chart.que = {};
            chart.area = 0.0;
            chart.faceIds.assign(1, chart.seedFace);
            chart.area = samples[chart.seedFace].area;
            faceLabels[chart.seedFace] = c;
        }

        // Enqueue neighboring faces
        for (int c = 0; c < numSeeds; ++c) {
            auto &chart = charts[c];
            const Face *f = mesh.face(chart.seedFace);
            for (auto he_it = f->he_begin(); he_it != f->he_end(); ++he_it) {
                const Face *neightbor = he_it->rev()->face();
                if (neightbor->isHole() || faceLabels[neightbor->index()] != -1) {
                    continue;
                }

                // Compute the cost for (chart, faceId)
                const auto next = static_cast<uint32_t>(neightbor->index());
                enqueue(c, next);
            }
        }

        while (true) {
            for (int c = 0; c < numSeeds; ++c) {
                auto &chart = charts[c];
                while (!chart.que.empty()) {
                    const auto [cost, faceId] = chart.que.top();
                    if (faceLabels[faceId] != -1) {
                        chart.que.pop();
                        continue;
                    }
                    break;
                }
            }

            int bestChart = -1;
            double bestCost = std::numeric_limits<double>::max();
            for (int c = 0; c < numSeeds; ++c) {
                auto &chart = charts[c];
                if (!chart.que.empty()) {
                    const auto cost = chart.que.top().first / std::pow(chart.area, beta);
                    if (cost < bestCost) {
                        bestCost = cost;
                        bestChart = c;
                    }
                }
            }

            // No more candidates
            if (bestChart == -1) {
                break;
            }

            // Process the candidate face
            auto &chart = charts[bestChart];
            const uint32_t faceId = chart.que.top().second;
            chart.que.pop();

            faceLabels[faceId] = bestChart;
            chart.faceIds.push_back(faceId);
            chart.area += samples[faceId].area;
            chart.que = {};

            for (const uint32_t memberId : chart.faceIds) {
                const Face *f = mesh.face(memberId);
                for (auto he_it = f->he_begin(); he_it != f->he_end(); ++he_it) {
                    const Face *neighbor = he_it->rev()->face();
                    const int candId = neighbor->index();

                    if (neighbor->isHole() || faceLabels[candId] != -1) {
                        continue;
                    }

                    enqueue(bestChart, candId);
                }
            }

            const Face *f = mesh.face(faceId);
            for (auto he_it = f->he_begin(); he_it != f->he_end(); ++he_it) {
                const Face *neighbor = he_it->rev()->face();
                if (neighbor->isHole() || faceLabels[neighbor->index()] != -1) {
                    continue;
                }

                const auto next = static_cast<uint32_t>(neighbor->index());
                enqueue(bestChart, next);
            }
        }

        // Update the proxy and the seed
        for (int c = 0; c < numSeeds; ++c) {
            // Update the proxy
            auto &chart = charts[c];
            chart.proxy = fitProxy(samples, chart.faceIds);

            // Compute the chart center
            Vec3 centroid = Vec3(0.0, 0.0, 0.0);
            double sumArea = 0.0;
            for (const uint32_t faceId : chart.faceIds) {
                centroid += samples[faceId].area * mesh.face(faceId)->centroid();
                sumArea += samples[faceId].area;
            }
            centroid /= sumArea;

            std::vector<std::tuple<double, double, uint32_t>> candidates;
            for (const uint32_t faceId : chart.faceIds) {
                const double cost = chart.proxy.fitError(samples[faceId].normal);
                const Vec3 delta = mesh.face(faceId)->centroid() - centroid;
                candidates.emplace_back(cost, length(delta), faceId);
            }

            std::sort(candidates.begin(), candidates.end());
            const int numCands = std::min(10, static_cast<int>(candidates.size()));

            double bestDist = std::numeric_limits<double>::max();
            int bestFaceId = -1;
            for (int i = 0; i < numCands; ++i) {
                const double dist = std::get<1>(candidates[i]);
                const uint32_t faceId = std::get<2>(candidates[i]);
                if (dist < bestDist) {
                    bestDist = dist;
                    bestFaceId = faceId;
                }
            }

            chart.seedFace = bestFaceId;
        }
    }

    // 3. Fill holes
    int numCharts = numSeeds;
    for (int i = 0; i < numFaces; ++i) {
        if (faceLabels[i] == -1 && !mesh.face(i)->isHole()) {
            std::queue<int> que;
            que.push(i);
            while (!que.empty()) {
                const int current = que.front();
                que.pop();

                if (faceLabels[current] != -1) {
                    continue;
                }

                faceLabels[current] = numCharts;

                const Face *f = mesh.face(current);
                for (auto he_it = f->he_begin(); he_it != f->he_end(); ++he_it) {
                    const Face *neighbor = he_it->rev()->face();
                    if (neighbor->isHole() || faceLabels[neighbor->index()] != -1) {
                        continue;
                    }

                    que.push(neighbor->index());
                }
            }

            numCharts++;
        }
    }

    return faceLabels;
}

}  // namespace tinymesh
