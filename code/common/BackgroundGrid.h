#pragma once

#ifndef _BACKGROUND_GRID_H_
#define _BACKGROUND_GRID_H_

#include<cmath>
#include <EigenUtil.h>
#include <common/UtilMath.h>
namespace sk
{

    struct BGrid2D
    {
        cfloat dis = 0.0f;
    };

    cvector2ui calc_grid_position(sk::cvector2d& grid_pos, const cfloat& cell_size);

    unsigned calc_grid_hashvalue(const sk::cvector2ui& grid_pos, const sk::cvector2ui& grid_size);

    unsigned calc_grid_hashvalue(const sk::cvector2d& grid_pos, const cfloat& cell_size, const sk::cvector2ui& grid_size);

    unsigned calc_grid_hashvalue_double(const sk::cvector2d& grid_pos, const cfloat& cell_size, const sk::cvector2ui& grid_size);

    cfloat interpolate_dis(cvector2d& pos, const cfloat& cell_size, const sk::cvector2ui& grid_size, BGrid2D* dBgrid);
   
}
#endif // !