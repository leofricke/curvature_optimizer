#pragma once

#ifdef _OPENMP
#include <omp.h>
#endif

/**
* Restricts OpenMP to a single thread while it is alive and restores the previous thread count afterwards.
* Does nothing if the guard is disabled or OpenMP is not available.
* Note that the OpenMP thread count is a process-wide setting, so the guard affects all threads.
*/
class SingleThreadGuard
{
public:
    explicit SingleThreadGuard(bool enabled = true)
        : m_enabled(enabled)
    {
#ifdef _OPENMP
        if (m_enabled)
        {
            m_numThreads = omp_get_max_threads();
            omp_set_num_threads(1);
        }
#endif
    }

    ~SingleThreadGuard()
    {
#ifdef _OPENMP
        if (m_enabled)
        {
            omp_set_num_threads(m_numThreads);
        }
#endif
    }

    SingleThreadGuard(const SingleThreadGuard&) = delete;
    SingleThreadGuard& operator=(const SingleThreadGuard&) = delete;

private:
    bool m_enabled;
    int m_numThreads = 1;
};