
#include <PMG/cpu2DT_ParticleRelaxationSystem.h>
#include <PMG/cpu2DT_BoundaryRelaxation.h>
#include <PMG/cpu2DT_DomainRelaxation.h>
#include <common/Particle2D.h>
#include <common/SPHParam2D.h>
#include <common/BackgroundGrid.h>
#include <iostream>
namespace sk
{
    ParticleRelaxationSystem2DT::ParticleRelaxationSystem2DT()
    {
    };

    ParticleRelaxationSystem2DT::~ParticleRelaxationSystem2DT()
    {
    };

    void ParticleRelaxationSystem2DT::perform_relaxation(Particle2D* hMem, SPHParam2D* hParam, BGrid2D* hBgrid, float2* hGeometry, int* hBgridCellFlag)
    {
        Particle2D* boundary_part = new Particle2D[hParam->num_boundary_particles];
        copy_part_data(hMem, boundary_part, hParam->num_particles - hParam->num_boundary_particles, hParam->num_boundary_particles);
        BoundaryRelaxation2DT boundary_relaxation;

        std::clock_t start_time1 = std::clock();
        boundary_relaxation.perform_relaxation(boundary_part, hBgrid, hGeometry, hParam);
        std::clock_t end_time1 = std::clock();
        cfloat elapsed_secs = cfloat(end_time1 - start_time1) / CLOCKS_PER_SEC;
        copy_part_data_reverse(boundary_part, hMem, hParam->num_particles - hParam->num_boundary_particles, hParam->num_boundary_particles);
        //ÊÍ·ÅÄÚ´æ
        delete[] boundary_part;
        if (false)
        {
            exit(0);
        }

        DomainRelaxation2DT domain_relaxation;
        std::clock_t start_time = std::clock();
        domain_relaxation.perform_relaxation(hMem, hParam, hBgrid, hGeometry, hBgridCellFlag);
        std::clock_t end_time = std::clock();
        elapsed_secs = cfloat(end_time - start_time) / CLOCKS_PER_SEC;
        if (false)
        {
            exit(0);
        }
    }

    void ParticleRelaxationSystem2DT::copy_part_data(Particle2D* input, Particle2D* output, uint start_pos, uint len)
    {
        for (uint i = 0; i < len; ++i)
        {
            output[i] = input[i + start_pos];
        }
    }

    void ParticleRelaxationSystem2DT::copy_part_data_reverse(Particle2D* input, Particle2D* output, uint start_pos, uint len)
    {
        for (uint i = 0; i < len; ++i)
        {
            output[start_pos + i] = input[i];
        }
    }
}

