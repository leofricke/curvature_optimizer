#include <gtest/gtest.h>

#include "curvature_optimizer/energies/PolygonPlanarityEnergy.h"
#include "curvature_optimizer/CurvatureOptimizerWorkspace.h"

#include "TestFilesUtil.h"
#include "DerivativeTestUtil.h"
#include <pmp/io/io.h>

class PolygonPlanarityEnergyTest : public testing::Test
{
public:
    PolygonPlanarityEnergyTest()
        : ws(mesh)
    {
        read(mesh, getTestFile("two_quads_bend.obj"));

        ws.m_dualAreaMode = DualAreaMode::Barycentric;
        ws.initMeshData();
        ws.m_dofs.init({});
    }

    pmp::SurfaceMesh mesh;
    CurvatureOptimizerWorkspace ws;
};

TEST_F(PolygonPlanarityEnergyTest, TestPolygonPlanarityEnergyJacobian)
{
    Eigen::VectorXd& dofs = ws.m_dofs.getDofs();
    GaussNewtonEnergyFunction energyFunc({ std::make_shared<PolygonPlanarityEnergy>(ws) });
    energyFunc.setBuildFullJacobian(true);
    energyFunc.evaluateEnergyAndGradient(dofs);

    const double eps = 1e-8;
    for (size_t j = 0; j < static_cast<size_t>(dofs.size()); ++j)
    {
        const double orig = dofs[j];

        dofs[j] = orig + eps;
        ws.updateGeometry(dofs);
        energyFunc.evaluateEnergy(dofs);
        const Eigen::VectorXd r_plus = energyFunc.residual();

        dofs[j] = orig - eps;
        ws.updateGeometry(dofs);
        energyFunc.evaluateEnergy(dofs);
        const Eigen::VectorXd r_minus = energyFunc.residual();

        dofs[j] = orig;
        ws.updateGeometry(dofs);

        for (size_t i = 0; i < energyFunc.numResiduals(); ++i)
        {
            const double d = (r_plus[i] - r_minus[i]) / (2.0 * eps);
            EXPECT_TRUE(checkDeriv(energyFunc.jacobian().coeff(static_cast<int>(i), static_cast<int>(j)), d));
        }
    }
}
