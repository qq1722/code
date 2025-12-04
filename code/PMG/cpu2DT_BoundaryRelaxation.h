#pragma once

#ifndef __BOUNDARY_RELAXATION_2DT_H__
#define __BOUNDARY_RELAXATION_2DT_H__

#include <common/BackgroundGrid.h>
#include <common/SPHParam2D.h>
namespace sk
{
	class CPU_Cell
	{
	public:
		Particle2D* head;
	};

	class BoundaryRelaxation2DT
	{
	public:
		BoundaryRelaxation2DT();
		~BoundaryRelaxation2DT();

	public:
		void perform_relaxation(Particle2D* hMem,
			BGrid2D* hBgrid,
			float2* hGeometry,
			SPHParam2D* hParam);

	public:
		void build_grid();
		void compute_boundary_force();
		float2 compute_boundary_cell_pressure(uint index, int2 neighbor);
		cfloat calc_max_particle_speed();
		void integrate_boundary_velocity();
		cfloat calc_time_step(cfloat max_speed, cfloat cfl, cfloat h);
		cfloat calc_avg_adj_boundary();

	private:
		CPU_Cell* m_cells;
		Particle2D* m_particles;
		BGrid2D* m_bgrid;
		float2* m_geometry;
		SPHParam2D* m_param;
		size_t m_num_particles;
	};
}

#endif // !
