

#include "MarchingSquares.h"
#include <common/Precisions.h>
#include <common/Foundation.cuh>
namespace sk
{

    const int edgeTable[16][4] = {
    {-1, -1, -1, -1}, {0, 3, -1, -1}, {1, 0, -1, -1}, {1, 3, -1, -1},
    {2, 1, -1, -1}, {0, 3, 2, 1},    {2, 0, -1, -1}, {2, 3, -1, -1},
    {3, 2, -1, -1}, {0, 2, -1, -1},  {1, 0, 3, 2},   {1, 2, -1, -1},
    {3, 1, -1, -1}, {0, 1, -1, -1},  {3, 0, -1, -1}, {-1, -1, -1, -1}
    };


    MarchingSquares::MarchingSquares() {};
    MarchingSquares::~MarchingSquares() 
    {
        delete[] m_point_flag;
    };


    void MarchingSquares::set_params(unsigned width, unsigned height, cfloat& bcell_size, std::vector<cvector2d>& geometry)
    {
        m_width = width;
        m_height = height;
        m_bcell_size = bcell_size;
        m_num_cells = (width - 1) * (height - 1);
        m_geometry = geometry;
        m_cell_flag = new int[m_num_cells];
    }

    void MarchingSquares::perform()
    {
        m_point_flag = new int[m_width * m_height];

        // 计算每个点是否在多边形内部
        auto is_point_inside_polygon_lambda = [&](cvector2ui& p) {
            cvector2d pd = { cfloat(p[0]) * m_bcell_size, cfloat(p[1]) * m_bcell_size };
            bool is_inside = is_point_inside_polygon(pd, m_geometry);
            int index = p[1] * m_width + p[0];
            m_point_flag[index] = is_inside ? 1 : 0;
            };

        //标记单元内外标签
        auto mark_cell_flag_lambda = [&](cvector2ui& cell) {
            unsigned j = cell[1];
            unsigned i = cell[0];
            // 当前单元格的 4 个点的标签
            // 当前单元格的 4 个点的标签
            bool is_cell_inside[4];
            is_cell_inside[0] = m_point_flag[j * m_width + i];
            is_cell_inside[1] = m_point_flag[(j + 1) * m_width + i];
            is_cell_inside[2] = m_point_flag[(j + 1) * m_width + i + 1];
            is_cell_inside[3] = m_point_flag[j * m_width + i + 1];

            // 根据标量值生成 4 位二进制的配置索引
            int cellIndex = 0;
            if (is_cell_inside[0])
                cellIndex |= 1;
            if (is_cell_inside[1])
                cellIndex |= 2;
            if (is_cell_inside[2])
                cellIndex |= 4;
            if (is_cell_inside[3])
                cellIndex |= 8;

            if (cellIndex == 15)
            {
                m_cell_flag[j * (m_width - 1) + i] = 1;
            }
            else if (cellIndex == 0)
            {
                m_cell_flag[j * (m_width - 1) + i] = -1;
            }
            else
            {
                m_cell_flag[j * (m_width - 1) + i] = 0;
            }
            };

            cvector2d p;
            for (unsigned j = 0; j < m_height; ++j)
            {
                for (unsigned i = 0; i < m_width; ++i)
                {
                    cvector2ui pi = { i, j };
                    is_point_inside_polygon_lambda(pi);
                };
            }
        {
            for (unsigned j = 0; j < m_height - 1; ++j) {
                for (unsigned i = 0; i < m_width - 1; ++i) {
                    cvector2ui cell = { i, j };
                    mark_cell_flag_lambda(cell);
                }

            }
        }
    }


    // 判断点是否在多边形内部（射线法）
    bool MarchingSquares::is_point_inside_polygon(const cvector2d& p, const std::vector<cvector2d>& polygon)
    {
        int intersections = 0;
        int n = polygon.size();

        for (int i = 0; i < n; ++i) {
            cvector2d v1 = polygon[i];
            cvector2d v2 = polygon[(i + 1) % n];  // 多边形边的下一个点

            // 排除与射线平行的边(当射线与边平行时，如果两条线距离小于阈值，则认为两条线相交)
            if (v1[1] == v2[1])
            {
                if (std::abs(v1[1] - p[1]) > GEO_ERROR)
                    continue;

                if ((std::abs(v1[0] - p[0]) < GEO_ERROR) || (std::abs(v2[0] - p[0]) < GEO_ERROR))
                    return false;

                if ((v1[0] > p[0]) != (v2[0] > p[0]))
                    return false;
            }

            // 检查射线是否与边相交
            if (((v1[1] > p[1]) != (v2[1] > p[1])) &&
                (p[0] <= (v2[0] - v1[0]) * (p[1] - v1[1]) / (v2[1] - v1[1]) + v1[0]))
            {
                intersections++;
            }
        }
        return intersections % 2 == 1;  // 奇数为内部，偶数为外部
    }

    int* MarchingSquares::get_cell_flag()
    {
        return m_cell_flag;
    }

    void MarchingSquares::calc_sdf(BGrid2D* bg_grid)
    {
        size_t sz = m_geometry.size();
        float2* h_geometry = (float2*)malloc(sz * sizeof(float2));
        cfloat* h_sdf = (cfloat*)malloc(m_width * m_height * sizeof(cfloat));
        for (unsigned i = 0; i < sz; ++i)
        {
            h_geometry[i].x = m_geometry[i].x();
            h_geometry[i].y = m_geometry[i].y();
        }


        {
            for (unsigned j = 0; j < m_height; ++j)
            {
                for (unsigned i = 0; i < m_width; ++i)
                {
                    unsigned idx = j * m_width + i;
                    cfloat x = i * m_bcell_size;
                    cfloat y = j * m_bcell_size;
                    float2 p{ x, y };
                    cfloat sdf_val = closest_dis_to_polygon(p, h_geometry, sz);
                    bg_grid[idx].dis = m_point_flag[idx] ? sdf_val : (-sdf_val);
                };
            }
        }

        free(h_geometry);
        free(h_sdf);

    }
}

