#pragma once


#ifndef __SPHPARAM2D_H__
#define __SPHPARAM2D_H__

#include <common/UtilMath.h>
namespace sk
{
	class SPHParam2D
	{
	public:
		uint num_particles;
		uint num_boundary_particles;
		uint num_geometries;

		cfloat mass;
		cfloat h;
		cfloat h2;
		cfloat dh2;//用于判断边界粒子（2倍步长的平方）
		cfloat th2;//用于判断边界粒子（3倍步长的平方）
		cfloat t;
		cfloat alpha;
		cfloat cell_size;

		uint2 grid_size;
		float2 world_size;
		float2 bound_box;
		uint tot_cell;

		cfloat wall_damping;
		cfloat viscosity;
		cfloat target_density;
		cfloat reference_pressure;
		cfloat cfl;//取值范围0.1~0.5
		cfloat cfl_boundary;//边界缩小取值范围0.1~0.3

		//背景网格参数
		uint2 bg_grid_size;
		cfloat bg_cell_size;
		uint bg_tot_cell;
	};
}
#endif // !
