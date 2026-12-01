#include <gtest/gtest.h>

#include "curvature_optimizer/energies/PositionEnergy.h"
#include "curvature_optimizer/CurvatureOptimizerWorkspace.h"
#include "curvature_optimizer/TargetData.h"

#include "TestFilesUtil.h"
#include "DerivativeTestUtil.h"
#include <pmp/io/io.h>

class PositionEnergyTest : public testing::Test
{
public:
    PositionEnergyTest()
        : ws(mesh)
    {
        read(mesh, getTestFile("cylinder_low.off"));

        ws.m_dualAreaMode = DualAreaMode::Barycentric;
        ws.initMeshData();
        ws.m_dofs.init({});

        for (pmp::Face f : mesh.faces())
        {
            targetPositions.emplace_back(BarycentricPoint(mesh.halfedge(f), 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0), Eigen::Vector3d::Zero());
        }
    }

    pmp::SurfaceMesh mesh;
    CurvatureOptimizerWorkspace ws;
    std::vector<TargetPosition> targetPositions;
};

TEST_F(PositionEnergyTest, TestPositionEnergyJacobian)
{
    Eigen::VectorXd& dofs = ws.m_dofs.getDofs();
    GaussNewtonEnergyFunction energyFunc({ std::make_shared<PositionEnergy>(ws, targetPositions) });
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
