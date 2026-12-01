#pragma once

#include <pmp/surface_mesh.h>
#include <Eigen/Core>
#include <cassert>
#include <vector>

/**
* Maps the positions of the free mesh vertices to a flat dof vector, 3 dofs per vertex, and owns that vector. Locked vertices have no dofs.
*/
class MeshDofs
{
public:
    explicit MeshDofs(pmp::SurfaceMesh& mesh)
        : m_mesh(mesh)
    {
    }

    void init(const std::vector<pmp::Vertex>& lockedVertices)
    {
        m_dofIdx.assign(m_mesh.vertices_size(), 0);
        for (pmp::Vertex locked : lockedVertices)
        {
            m_dofIdx[locked.idx()] = -1;
        }

        int idx = 0;
        for (pmp::Vertex v : m_mesh.vertices())
        {
            if (m_dofIdx[v.idx()] >= 0)
            {
                m_dofIdx[v.idx()] = idx;
                idx += 3;
            }
        }

        m_dofs.resize(idx);
        for (pmp::Vertex v : m_mesh.vertices())
        {
            const int d = dofIdx(v);
            if (d >= 0)
            {
                m_dofs.segment<3>(d) = static_cast<Eigen::Vector3d>(m_mesh.position(v));
            }
        }
    }

    void clear()
    {
        m_dofIdx.clear();
        m_dofs.resize(0);
    }

    /**
    * Index of the first dof of v, -1 if v is locked.
    */
    int dofIdx(pmp::Vertex v) const
    {
        assert(v.idx() < m_dofIdx.size());
        return m_dofIdx[v.idx()];
    }

    size_t numDofs() const
    {
        return static_cast<size_t>(m_dofs.size());
    }

    const Eigen::VectorXd& getDofs() const
    {
        return m_dofs;
    }

    Eigen::VectorXd& getDofs()
    {
        return m_dofs;
    }

    void updateMesh()
    {
        for (pmp::Vertex v : m_mesh.vertices())
        {
            const int idx = dofIdx(v);
            if (idx >= 0)
            {
                m_mesh.position(v) = m_dofs.segment<3>(idx);
            }
        }
    }

private:
    pmp::SurfaceMesh& m_mesh;
    std::vector<int> m_dofIdx;
    Eigen::VectorXd m_dofs;
};
