#pragma once

#ifndef PARTICLE_RELAXATION_SYSTEM_2DT_H
#define PARTICLE_RELAXATION_SYSTEM_2DT_H
#include <common/UtilMath.h>
#include <common/Particle2D.h>
#include <common/SPHParam2D.h>
#include <common/BackgroundGrid.h>
namespace sk
{
    class ParticleRelaxationSystem2DT
    {
    public:
        ParticleRelaxationSystem2DT();
        ~ParticleRelaxationSystem2DT();

    public:
        static void perform_relaxation(Particle2D* hMem, SPHParam2D* hParam, BGrid2D* hBgrid, float2* hGeometry, int* hBgridCellFlag);
    
    private:
        static void copy_part_data(Particle2D* input, Particle2D* output, uint start_pos, uint len);
        static void copy_part_data_reverse(Particle2D* input, Particle2D* output, uint start_pos, uint len);
    
    };

}

#endif // PARTICLE_RELAXATION_SYSTEM_H