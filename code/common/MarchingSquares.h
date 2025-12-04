#pragma once

#ifndef _MARCHING_SQUARES_H___
#define _MARCHING_SQUARES_H___

#include <Common/BackgroundGrid.h>

namespace sk
{
   
    class MarchingSquares
    {
    public:
        MarchingSquares();
        ~MarchingSquares();

        void set_params(unsigned width, unsigned height, cfloat& bcell_size, std::vector<cvector2d>& geometry);
        void perform();
        int* get_cell_flag();
        void calc_sdf(BGrid2D* bg_grid);

    private:
        bool is_point_inside_polygon(const cvector2d& p, const std::vector<cvector2d>& polygon);
    private:
        unsigned m_width;
        unsigned m_height;
        unsigned m_num_cells;
        cfloat m_bcell_size;
        int* m_cell_flag;//-1:outside, 0:insect,1:inside
        int* m_point_flag;//-1:outside, 0:insect,1:inside
        std::vector<cvector2d> m_geometry;//¼¸ºÎ±ß½ç
    };

}


#endif // !

