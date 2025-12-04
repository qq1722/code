
#ifndef __GPU_SPHSYSTEM_H__
#define __GPU_SPHSYSTEM_H__

#include <common/Precisions.h>
#include <EigenUtil.h>
#include <common/BackgroundGrid.h>
#include <common/UtilMath.h>
#include <common/Particle2D.h>
#include <common/SPHParam2D.h>

namespace sk
{
	class SPHSystem2D
	{
	public:
		Particle2D* hMem;
		SPHParam2D* hParam;
		BGrid2D* hBGrid2D;
		float2* hBoundarys;
		int* hBGridCellFlag;

	public:
		void init_particels(const std::vector<sk::cvector2d>& boundary_particels, 
			const std::vector<sk::cvector2d>& indomain_particels,
			const std::vector<sk::cvector2d>& feature_particels);
		void init_indomain_particle(const std::vector<sk::cvector2d>& particels);
		void init_boundary_particle(const std::vector<sk::cvector2d>& particels);
		void init_feature_particle(const std::vector<sk::cvector2d>& particels);
		void init_param(const cfloat& mesh_size, const uint& particla_num, const cfloat& target_density,
			const uint& boundary_particle_num, const uint& max_iter, const std::array<uint, 2> bg_grid_size, cfloat bg_cell_size,
			const std::array<cfloat, 2> model_size);
		void clac_worldsize();
		void set_bgrid(BGrid2D* bgrid, int* bgrid_cell_flag);
		void set_boundary(const std::vector<sk::cvector2d>& boundary_particels);
	public:
		SPHSystem2D();
		~SPHSystem2D();
		void relaxation_2dt_cpu();
		void add_particle(const float2& pos, const float2& vel, const bool& is_boundary = false, const bool is_feature = false);
	};

}//namespace sk
#endif
