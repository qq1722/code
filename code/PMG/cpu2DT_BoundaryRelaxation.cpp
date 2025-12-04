
#include <fstream>
#include <common/Foundation.cuh>
#include <PMG/cpu2DT_BoundaryRelaxation.h>
#include <common/SPHKernel.cuh>
#include <common/Precisions.h>
namespace sk
{
  
    BoundaryRelaxation2DT::BoundaryRelaxation2DT()
    {
    };

    BoundaryRelaxation2DT::~BoundaryRelaxation2DT()
    {
    };

    void BoundaryRelaxation2DT::perform_relaxation(Particle2D* hMem,
        BGrid2D* hBgrid,
        float2* hGeometry,
        SPHParam2D* hParam)
    {
        //初始化数据
        m_particles = hMem;
        m_bgrid = hBgrid;
        m_geometry = hGeometry;
        m_param = hParam;
        m_cells = new CPU_Cell[hParam->tot_cell];
        m_num_particles = hParam->num_boundary_particles;
        // 计算所需的临时存储空间
        uint num_particle = hParam->num_boundary_particles;
        std::vector<cfloat>avgs;
        avgs.reserve(MAX_ITER_BOUND);

        std::vector<std::pair<uint, cfloat>>times;
        times.reserve(51);
        uint sample_step = uint(MAX_ITER_BOUND / 50.0);
        times.push_back(std::make_pair(0, 0.0));
        clock_t start_time = clock();
        for (size_t i = 0; i <= MAX_ITER_BOUND; ++i)
        {
            //计算hash
            build_grid();
            //计算力
            compute_boundary_force();

            //计算时间步长
            cfloat max_speed = calc_max_particle_speed();
            cfloat time_step = calc_time_step(max_speed, m_param->cfl_boundary, m_param->cell_size);
            m_param->t = time_step;
            //时间积分
            integrate_boundary_velocity();
            if (true)
            {
                cfloat avg = calc_avg_adj_boundary();
                avgs.emplace_back(avg);
            }
            if (false)
            {
                if (i % sample_step == 0 && i != 0)
                {
                    clock_t end_time = clock();
                    cfloat time_used = (cfloat)(end_time - start_time) / (cfloat)CLOCKS_PER_SEC;
                    times.emplace_back(std::make_pair(i, times.back().second + time_used));
                    start_time = end_time;
                }
            }
        }
       
    }

    void BoundaryRelaxation2DT::build_grid()
    {
        if (false)
        {
            //0.19432106 0.62906253 0.0
            float2 pos = make_float2(0.19432106, 0.62906253);
            int2 cell_pos = calc_grid_pos(pos, m_param->cell_size);
            uint hash = calc_grid_hash(cell_pos, m_param->grid_size);
            printf("cell_pos: %d %d, hash: %d\n", cell_pos.x, cell_pos.y, hash);

            //0.19594128 0.62740094 0.0
            float2 pos2 = make_float2(0.19300343, 0.62686305);
            int2 cell_pos2 = calc_grid_pos(pos2, m_param->cell_size);
            uint hash2 = calc_grid_hash(cell_pos2, m_param->grid_size);
            printf("cell_pos2: %d %d, hash2: %d\n", cell_pos2.x, cell_pos2.y, hash2);


        }


        for (uint i = 0; i < m_param->tot_cell; ++i)
            m_cells[i].head = NULL;

        Particle2D* p;
        uint hash;
        for (uint i = 0; i < m_num_particles; ++i)
        {
            p = &(m_particles[i]);
            auto cellPos = calc_grid_pos(p->pos, m_param->cell_size);
            hash = calc_grid_hash(cellPos,m_param->grid_size);

            if (m_cells[hash].head == NULL)
            {
                p->next = NULL;
                m_cells[hash].head = p;
            }
            else
            {
                p->next = m_cells[hash].head;
                m_cells[hash].head = p;
            }
        }
    }

    void BoundaryRelaxation2DT::compute_boundary_force()
    {
        for (size_t i = 0; i < m_num_particles; ++i)
        {
            int2 cell_pos = calc_grid_pos(m_particles[i].pos, m_param->cell_size);
            float2 total_force = make_float2(0.0f, 0.0f);
            for (int y = -2; y <= 2; y++)
            {
                for (int x = -2; x <= 2; x++)
                {
                    int2 neighbor_pos = cell_pos + make_int2(x, y);
                    total_force = total_force + compute_boundary_cell_pressure(i, neighbor_pos);
                }
            }
            m_particles[i].acc = total_force;
        }
    }

    float2 BoundaryRelaxation2DT::compute_boundary_cell_pressure(uint index, int2 neighbor)
    {
        float2 total_cell_force = make_float2(0.0f);
        uint grid_hash = calc_grid_hash(neighbor, m_param->grid_size);
        if (grid_hash == 0xffffffff)
            return total_cell_force;
        
        Particle2D* p = &(m_particles[index]);
        Particle2D* np;

        cfloat h = m_param->cell_size;
        cfloat target_density = m_param->target_density;

        float2 rel_pos;
        cfloat r;

        np = m_cells[grid_hash].head;
        while (np != NULL)
        {
            if (!np->is_boundary)
                continue;

            rel_pos = p->pos - np->pos;
            r = std::sqrt(rel_pos.x * rel_pos.x + rel_pos.y * rel_pos.y);
            if (r < 2 * h && r > INF)
            {
                cfloat tempitem1 = m_param->reference_pressure / (target_density * target_density)
                    + m_param->reference_pressure / (target_density * target_density);
                float2 pressure_force = tempitem1 * kernel_1_adaptive(r, h) * (rel_pos / r);
                total_cell_force = total_cell_force - pressure_force;
            }
            np = np->next;
        }
        return total_cell_force;
    }

    cfloat BoundaryRelaxation2DT::calc_max_particle_speed()
    {
        cfloat max_speed = 0.0f;
        for (size_t i = 0; i < m_num_particles; ++i)
        {
            Particle2D* p = &(m_particles[i]);
            float2 vel = p->acc;
            cfloat speed = vel.x * vel.x + vel.y * vel.y;
            max_speed = std::max (max_speed, speed);
        }
        max_speed = std::sqrt(max_speed);
        return max_speed;
    }

    void BoundaryRelaxation2DT::integrate_boundary_velocity()
    {
        for (size_t i = 0; i < m_num_particles; ++i)
        {
            Particle2D* p = &(m_particles[i]);
            if (p->is_feature)
                return;

            //投影
            float2 v0 = p->acc;
            uint edge_index = closest_edge_to_polygon(p->pos, m_geometry, m_param->num_geometries);
            float2 v1 = m_geometry[edge_index] - m_geometry[(edge_index + 1) % m_param->num_geometries];
            calc_projected_velocity(v0, v1);
            p->acc = v0;
            cfloat h = m_param->cell_size;
            cfloat v = std::sqrt(p->acc.x * p->acc.x + p->acc.y * p->acc.y);
            p->vel = make_float2(0.0f, 0.0f);
            p->vel = p->vel + p->acc * m_param->t;
            p->pos = p->pos + p->vel * m_param->t;

            //投影到原始边界
            p->pos = closest_point_to_polygon(p->pos, m_geometry, m_param->num_geometries);
        }
      
    }

    cfloat BoundaryRelaxation2DT::calc_time_step(cfloat max_speed, cfloat cfl, cfloat h)
    {
        if (max_speed < 0.000001f)
        {
            return 0.01f;
        }
        if (max_speed > 0.0f)
        {
            return cfl * h / max_speed;
        }
        else
        {
            return 0.001f;
        }
    }

    cfloat BoundaryRelaxation2DT::calc_avg_adj_boundary()
    {
        std::vector<uint>adj_nums(m_num_particles, 0);
        for (uint i = 0; i < m_num_particles; ++i)
        {
            uint adj_num = 0;
            Particle2D* p = &(m_particles[i]);
            Particle2D* np;
            uint neighbor_index;
            float2 rel_pos;
            cfloat r2;
            int2 cell_pos = calc_grid_pos(p->pos, m_param->cell_size);
            //计算自适应步长
            cfloat h = m_param->cell_size;
            cfloat h2 = h * h;
            for (int y = -1; y <= 1; y++)
            {
                for (int x = -1; x <= 1; x++)
                {
                    int2 neighbor_pos = cell_pos + make_int2(x, y);
                    uint grid_hash = calc_grid_hash(neighbor_pos, m_param->grid_size);
                    if (grid_hash == 0xffffffff)
                        continue;
                    np = m_cells[grid_hash].head;
                    while (np != NULL)
                    {
                        rel_pos = np->pos - p->pos;
                        r2 = rel_pos.x * rel_pos.x + rel_pos.y * rel_pos.y;
                        if (r2 > INF && r2 < h2)
                        {
                            adj_num += 1;
                        }
                        np = np->next;
                    }
                }
            }
            adj_nums[i] = adj_num;
        }

        cfloat sum = 0.0f;
        std::for_each(adj_nums.begin(), adj_nums.end(), [&sum](uint num) { sum += num; });
        return sum / m_num_particles;
    }
}


