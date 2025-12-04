

#include "BackgroundGrid.h"


namespace sk 
{

    cvector2ui calc_grid_position(sk::cvector2d& grid_pos, const cfloat& cell_size)
    {
        cvector2ui grid_pos_ui;
        grid_pos_ui[0] = floor(grid_pos[0] / cell_size);
        grid_pos_ui[1] = floor(grid_pos[1] / cell_size);
        return grid_pos_ui;
    }

    unsigned calc_grid_hashvalue(const sk::cvector2ui& grid_pos, const sk::cvector2ui& grid_size)
    {
        unsigned x = grid_pos[0];
        unsigned y = grid_pos[1];
        if (x < 0 || x >= grid_size[0] || y < 0 || y >= grid_size[1])
        {
            return (unsigned)0xffffffff;
        }
        return ((unsigned)(y)) * grid_size[0] + (unsigned)(x);
    }

    unsigned calc_grid_hashvalue(const sk::cvector2d& grid_pos, const cfloat& cell_size, const sk::cvector2ui& grid_size)
    {

        unsigned x = floor(grid_pos[0] / cell_size);
        unsigned y = floor(grid_pos[1] / cell_size);
        return calc_grid_hashvalue(sk::cvector2ui(x, y), grid_size);
    }

    unsigned calc_grid_hashvalue_double(const sk::cvector2d& grid_pos, const cfloat& cell_size, const sk::cvector2ui& grid_size)
    {
        unsigned x = floor(grid_pos[0] / cell_size);
        unsigned y = floor(grid_pos[1] / cell_size);
        if (x < 0 || x >= grid_size[0] || y < 0 || y >= grid_size[1])
        {
            return (unsigned)0xffffffff;
        }
        return ((unsigned)(y)) * grid_size[0] + (unsigned)(x);
    }

    

    //插值局部步长
    cfloat interpolate_dis(cvector2d& pos, const cfloat& cell_size, const sk::cvector2ui& grid_size, BGrid2D* dBgrid)
    {
        cvector2ui p0 = calc_grid_position(pos, cell_size);
        cvector2ui p1 = cvector2ui(p0.x() + 1, p0.y());
        cvector2ui p2 = cvector2ui(p0.x(), p0.y() + 1);
        cvector2ui p3 = cvector2ui(p0.x() + 1, p0.y() + 1);

        unsigned bgrid_hash_0 = calc_grid_hashvalue(p0, grid_size);
        cfloat Q11 = dBgrid[bgrid_hash_0].dis;

        unsigned bgrid_hash_1 = calc_grid_hashvalue(p1, grid_size);
        cfloat Q21 = dBgrid[bgrid_hash_1].dis;

        unsigned bgrid_hash_2 = calc_grid_hashvalue(p2, grid_size);
        cfloat Q12 = dBgrid[bgrid_hash_2].dis;

        unsigned bgrid_hash_3 = calc_grid_hashvalue(p3, grid_size);
        cfloat Q22 = dBgrid[bgrid_hash_3].dis;

        cfloat x = pos.x();
        cfloat y = pos.y();

        cfloat x1 = p0.x() * cell_size;
        cfloat y1 = p0.y() * cell_size;

        cfloat x2 = p3.x() * cell_size;
        cfloat y2 = p3.y() * cell_size;

        cfloat denom = (x2 - x1) * (y2 - y1);

        // 插值计算
        cfloat result =
            (Q11 * (x2 - x) * (y2 - y) +
                Q21 * (x - x1) * (y2 - y) +
                Q12 * (x2 - x) * (y - y1) +
                Q22 * (x - x1) * (y - y1)) / denom;

        return result;
    }

}