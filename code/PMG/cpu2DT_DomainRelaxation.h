#pragma once

#ifndef DOMAIN_RELAXATION_2DT_H
#define DOMAIN_RELAXATION_2DT_H

#include <PMG/cpu2DT_BoundaryRelaxation.h>

namespace sk
{
    class DomainRelaxation2DT
    {
    public:
        DomainRelaxation2DT();
        ~DomainRelaxation2DT();

    public:
        void perform_relaxation(Particle2D* hMem, SPHParam2D* hParam, BGrid2D* hBgrid, float2* hGeometry, int* hBgridCellFlag);
    
    private:
        void build_grid();
        void compute_domain_force();
        void compute_domain_density();
        double calc_max_particle_speed();
        void integrate_domain_velocity();
        double calc_time_step(double max_speed, double cfl, double h);
        double compute_cell_density(uint index, int2 neighbor, double h);
        float2 compute_cell_force(uint index, int2 neighbor, double h, double target_density);
        void label_doman();
        double calc_avg_adj();

    private:
        CPU_Cell* m_cells;
        Particle2D* m_particles;
        BGrid2D* m_bgrid;
        float2* m_geometry;
        SPHParam2D* m_param;
        size_t m_num_particles;
    };
}


#endif // DOMAIN_RELAXATION_H