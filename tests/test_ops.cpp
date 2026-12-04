#include "gtest/gtest.h"

#include <cstdio>
#include <sstream>
#include <vector>
#include <tuple>
#include <algorithm>

#include "tinymesh/tinymesh.h"
using namespace tinymesh;

#include "test_utils.h"

class MeshOpsTest : public TinyMeshBaseTestWithParam {
public:
    MeshOpsTest() = default;
    virtual ~MeshOpsTest() = default;

    void SetUp() override {
        mesh.load(filename);
        mesh.fillHoles();
    }
};

// Operators

TEST_P(MeshOpsTest, GetLaplacian) {
    ASSERT_NO_FATAL_FAILURE(getMeshLaplacian(mesh, MeshLaplace::Adjacent));
    ASSERT_NO_FATAL_FAILURE(getMeshLaplacian(mesh, MeshLaplace::Cotangent));
    ASSERT_NO_FATAL_FAILURE(getMeshLaplacian(mesh, MeshLaplace::Belkin08));
}

TEST(MeshLaplacianTest, CotangentOnRightTriangle) {
    const Mesh mesh({ Vec3(0.0, 0.0, 0.0), Vec3(1.0, 0.0, 0.0), Vec3(0.0, 1.0, 0.0) }, { 0, 1, 2 });

    const EigenMatrix L = getMeshLaplacian(mesh, MeshLaplace::Cotangent);
    ASSERT_EQ(L.rows(), 3);
    ASSERT_EQ(L.cols(), 3);

    EigenMatrix3 expected;
    expected << 1.0, -0.5, -0.5, -0.5, 0.5, 0.0, -0.5, 0.0, 0.5;

    EXPECT_TRUE(L.isApprox(expected, 1e-12)) << L;
}

// Features

TEST_P(MeshOpsTest, GetHeatKernelSignatures) {
    auto L = getMeshLaplacian(mesh, MeshLaplace::Cotangent);
    const int K = std::min(200, static_cast<int>((int)L.rows()) - 1);
    ASSERT_NO_FATAL_FAILURE(getHeatKernelSignatures(L, K));
}

TEST_P(MeshOpsTest, GetPrincipalCurvatures) {
    ASSERT_NO_FATAL_FAILURE(getPrincipalCurvatures(mesh));
}

TEST_P(MeshOpsTest, GetPrincipalCurvaturesWithDerivatives) {
    ASSERT_NO_FATAL_FAILURE(getPrincipalCurvaturesWithDerivatives(mesh));
}

TEST_P(MeshOpsTest, GetFeatureLineField) {
    ASSERT_NO_FATAL_FAILURE(getFeatureLineField(mesh));
}

TEST(FeatureLineFieldTest, FlatTriangleHasNoDirections) {
    const Mesh mesh({ Vec3(0.0, 0.0, 0.0), Vec3(1.0, 0.0, 0.0), Vec3(0.0, 1.0, 0.0) }, { 0, 1, 2 });

    const auto [field, flags] = getFeatureLineFieldWithFlags(mesh);
    ASSERT_EQ(field.rows(), 3);
    ASSERT_EQ(field.cols(), 3);
    ASSERT_EQ(flags.size(), 3);
    EXPECT_TRUE(field.allFinite());
    EXPECT_TRUE(field.isZero(0.0));
    EXPECT_TRUE(flags.isZero(0.0));
}

TEST(HeatKernelSignatureTest, SmallMesh) {
    const Mesh mesh({ Vec3(0.0, 0.0, 0.0), Vec3(1.0, 0.0, 0.0), Vec3(0.0, 1.0, 0.0) }, { 0, 1, 2 });

    const auto L = getMeshLaplacian(mesh, MeshLaplace::Cotangent);
    const auto HKS = getHeatKernelSignatures(L, 2, 1);

    ASSERT_EQ(HKS.rows(), 3);
    ASSERT_EQ(HKS.cols(), 1);
    EXPECT_TRUE(HKS.allFinite());
}

static std::vector<std::string> filenames = {
    "torus.obj",
    "fandisk.ply",
    "bunny_mini.ply",
};

INSTANTIATE_TEST_SUITE_P(, MeshOpsTest, ::testing::ValuesIn(filenames));

TEST(MeshLaplacianTest, AdjacentOnTriangle) {
    const Mesh mesh({ Vec3(0.0, 0.0, 0.0), Vec3(1.0, 0.0, 0.0), Vec3(0.0, 1.0, 0.0) }, { 0, 1, 2 });

    const EigenMatrix L = getMeshLaplacian(mesh, MeshLaplace::Adjacent);
    ASSERT_EQ(L.rows(), 3);
    ASSERT_EQ(L.cols(), 3);

    EigenMatrix3 expected;
    expected << 2.0, -1.0, -1.0, -1.0, 2.0, -1.0, -1.0, -1.0, 2.0;

    EXPECT_TRUE(L.isApprox(expected, 1e-12)) << L;
}

TEST(DChartsTest, FittingThresholdControlsGrowthAcrossRightAngle) {
    Mesh mesh({ Vec3(0., 0., 0.), Vec3(1., 0., 0.), Vec3(0., 1., 0.), Vec3(0., 0., 1.) }, { 0, 1, 2, 1, 0, 3 });

    const auto split = segmentDCharts(mesh, 1, 1, 1., 0.7, 0.5, 0.2);
    const auto joined = segmentDCharts(mesh, 1, 1, 1., 0.7, 0.5, 1.1);

    ASSERT_EQ(split.size(), mesh.numFaces());
    ASSERT_EQ(joined.size(), mesh.numFaces());
    EXPECT_NE(split[0], split[1]);
    EXPECT_EQ(joined[0], joined[1]);
}
