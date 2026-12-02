#include "ops.h"

#include <span>
#include <queue>
#include <vector>
#include <tuple>
#include <limits>
#include <numeric>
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
    Vec3 centroid = Vec3(0.0, 0.0, 0.0);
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

std::vector<double> computeChartDistances(const Mesh &mesh, int chartId, uint32_t seedFace,
                                          std::span<const FaceSample> samples, std::span<const int> faceLabels) {
    std::vector<double> dist(samples.size(), std::numeric_limits<double>::infinity());
    std::priority_queue<Candidate, std::vector<Candidate>, std::greater<Candidate>> queue;

    dist[seedFace] = 0.0;
    queue.emplace(0.0, seedFace);

    while (!queue.empty()) {
        const auto [distance, current] = queue.top();
        queue.pop();
        if (distance > dist[current]) {
            continue;
        }

        const Face *face = mesh.face(current);
        for (auto he = face->he_begin(); he != face->he_end(); ++he) {
            const Face *neighbor = he->rev()->face();
            const int next = neighbor->index();
            if (neighbor->isHole() || faceLabels[next] != chartId) {
                continue;
            }

            const double nextDistance = distance + length(samples[next].centroid - samples[current].centroid);
            if (nextDistance < dist[next]) {
                dist[next] = nextDistance;
                queue.emplace(nextDistance, next);
            }
        }
    }
    return dist;
}

int chooseNewSeed(Mesh &mesh, std::span<const FaceSample> samples, std::span<const uint32_t> faceIds,
                  const DChartProxy &proxy) {
    Vec3 centroid = Vec3(0.0, 0.0, 0.0);
    double sumArea = 0.0;
    for (const uint32_t faceId : faceIds) {
        centroid += samples[faceId].area * mesh.face(faceId)->centroid();
        sumArea += samples[faceId].area;
    }
    centroid /= sumArea;

    std::vector<std::tuple<double, double, uint32_t>> candidates;
    for (const uint32_t faceId : faceIds) {
        const double cost = proxy.fitError(samples[faceId].normal);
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

    return bestFaceId;
}

}  // anonymous namespace

EigenVector_<int> segmentDCharts(Mesh &mesh, int numSeeds, int maxIterations, double alpha, double beta, double gamma,
                                 double Fmax) {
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
        samples[i].centroid = f->centroid();
    }

    for (int i = 0; i < numSeeds; ++i) {
        charts[i].proxy = fitProxy(samples, charts[i].faceIds);
    }

    std::vector<int> faceLabels(numFaces, -1);

    const auto rebuildQueue = [&](int chartId, DChartState &chart) {
        chart.que = {};
        const auto dist = computeChartDistances(mesh, chartId, chart.seedFace, samples, faceLabels);
        std::vector<bool> seen(numFaces, false);

        for (const uint32_t memberId : chart.faceIds) {
            const Face *member = mesh.face(memberId);
            for (auto he = member->he_begin(); he != member->he_end(); ++he) {
                const Face *candidate = he->rev()->face();
                const int t = candidate->index();
                if (candidate->isHole() || faceLabels[t] != -1 || seen[t]) {
                    continue;
                }
                seen[t] = true;

                const double fit = chart.proxy.fitError(samples[t].normal);
                if (fit >= Fmax) {
                    continue;
                }

                double distance = std::numeric_limits<double>::infinity();
                double inner = 0.0;
                double outer = 0.0;
                for (auto edge = candidate->he_begin(); edge != candidate->he_end(); ++edge) {
                    const Face *neighbor = edge->rev()->face();
                    const int u = neighbor->index();
                    if (!neighbor->isHole() && faceLabels[u] == chartId) {
                        const double w = length(samples[t].centroid - samples[u].centroid);
                        distance = std::min(distance, dist[u] + w);
                        inner += edge->length();
                    } else {
                        outer += edge->length();
                    }
                }

                const double key =
                    std::pow(fit, alpha) * std::pow(kPi * distance * distance, beta) * std::pow(outer / inner, gamma);
                chart.que.emplace(key, t);
            }
        }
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
            rebuildQueue(c, charts[c]);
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
            rebuildQueue(bestChart, charts[bestChart]);
        }

        // Update the proxy and the seed
        for (int c = 0; c < numSeeds; ++c) {
            // Update the proxy
            auto &chart = charts[c];
            chart.proxy = fitProxy(samples, chart.faceIds);

            // Compute the new seed face
            chart.seedFace = chooseNewSeed(mesh, samples, chart.faceIds, chart.proxy);
        }
    }

    // Check the count of unassigned faces
    int unassignedCount = 0;
    std::vector<int> assignedCounts(numSeeds, 0);
    for (int i = 0; i < numFaces; ++i) {
        if (mesh.face(i)->isHole()) {
            continue;
        }
        if (faceLabels[i] == -1) {
            unassignedCount++;
        } else {
            assignedCounts[faceLabels[i]]++;
        }
    }

    const double avgChartSize = static_cast<double>(numFaces - unassignedCount) / numSeeds;
    Info("D-Chart: {} charts (avg size: {:.2f}), {} faces remain unassigned after {} iterations", numSeeds,
         avgChartSize, unassignedCount, maxIterations);

    // 3. Fill holes
    const auto addFace = [&](int chartId, DChartState &chart, uint32_t faceId) {
        faceLabels[faceId] = chartId;
        chart.faceIds.push_back(faceId);
        chart.area += samples[faceId].area;
        rebuildQueue(chartId, chart);
    };

    int numCharts = numSeeds;
    for (int i = 0; i < numFaces;) {
        if (faceLabels[i] == -1 && !mesh.face(i)->isHole()) {
            // Initial assignment
            int count = 0;
            std::queue<int> que;
            que.push(i);
            while (!que.empty()) {
                const int current = que.front();
                que.pop();

                if (faceLabels[current] != -1) {
                    continue;
                }

                faceLabels[current] = numCharts;
                count++;

                const Face *f = mesh.face(current);
                for (auto he_it = f->he_begin(); he_it != f->he_end(); ++he_it) {
                    const Face *neighbor = he_it->rev()->face();
                    if (neighbor->isHole() || faceLabels[neighbor->index()] != -1) {
                        continue;
                    }

                    que.push(neighbor->index());
                }
            }

            // Construct a chart from the seed if the size is large enough
            if (count > 0.5 * avgChartSize) {
                // Fit the proxy
                std::vector<uint32_t> faceIds;
                for (int j = 0; j < numFaces; ++j) {
                    if (faceLabels[j] == numCharts) {
                        faceIds.push_back(j);
                    }
                }

                const auto proxy = fitProxy(samples, faceIds);
                const int newSeed = chooseNewSeed(mesh, samples, faceIds, proxy);

                // Chart growing
                DChartState chart;
                chart.proxy = proxy;
                chart.seedFace = newSeed;

                // Release the temporal assignment
                for (const uint32_t faceId : faceIds) {
                    faceLabels[faceId] = -1;
                }

                addFace(numCharts, chart, chart.seedFace);

                while (!chart.que.empty()) {
                    const auto next = static_cast<uint32_t>(chart.que.top().second);
                    chart.que.pop();
                    addFace(numCharts, chart, next);
                }
            }

            // Increase the chart count
            numCharts++;
        } else {
            ++i;
        }
    }

    return Eigen::Map<EigenVector_<int>>(faceLabels.data(), faceLabels.size());
}

}  // namespace tinymesh
