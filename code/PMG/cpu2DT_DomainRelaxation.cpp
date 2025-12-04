
#include <ParticleSystem2D.h>
#include <PMG/cpu2DT_DomainRelaxation.h>
#include <PMG/cpu2DT_BoundaryRelaxation.h>
#include <common/Foundation.cuh>
#include <common/SPHKernel.cuh>
namespace sk
{
    DomainRelaxation2DT::DomainRelaxation2DT()
    {
    };
    DomainRelaxation2DT::~DomainRelaxation2DT()
    {
    };



    void DomainRelaxation2DT::perform_relaxation(Particle2D* hMem, SPHParam2D* hParam, BGrid2D* hBgrid, float2* hGeometry, int* hBgridCellFlag)
    {
        //初始化数据
        m_particles = hMem;
        m_bgrid = hBgrid;
        m_geometry = hGeometry;
        m_param = hParam;
        m_cells = new CPU_Cell[hParam->tot_cell];
        m_num_particles = hParam->num_particles;
        std::vector<double> avgs;
       
        //总共取50个时间步数据
        std::vector<std::pair<uint, double>>times;
        times.reserve(51);
        uint sample_step = uint(MAX_ITER_DOMAIN /50.0);
        times.push_back(std::make_pair(0, 0.0));
        clock_t start_time = clock();
        for (size_t i = 0; i <= MAX_ITER_DOMAIN; ++i)
        {
            //计算hash
            build_grid();

            compute_domain_density();
            compute_domain_force();

            double max_speed = calc_max_particle_speed();
            double time_step = calc_time_step(max_speed, m_param->cfl, m_param->cell_size);
            m_param->t = time_step;

            label_doman();
            integrate_domain_velocity();

            if (false)
            {
                double avg = calc_avg_adj();
                avgs.push_back(avg);
            }
            if (false)
            {
                if (i % sample_step == 0 && i != 0 && i < 200)
                {
                    /*clock_t end_time = clock();
                    double time_used = (double)(end_time - start_time) / (double)CLOCKS_PER_SEC;
                    times.emplace_back(std::make_pair(i, time_used + times.back().second));
                    start_time = end_time;*/
                }
                
            }
        }
    }

    void DomainRelaxation2DT::build_grid()
    {
        for (uint i = 0; i < m_param->tot_cell; ++i)
            m_cells[i].head = NULL;

        Particle2D* p;
        uint hash;
        for (uint i = 0; i < m_num_particles; ++i)
        {
            p = &(m_particles[i]);
            auto cellPos = calc_grid_pos(p->pos, m_param->cell_size);
            hash = calc_grid_hash(cellPos, m_param->grid_size);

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

    double DomainRelaxation2DT::calc_max_particle_speed()
    {
        double max_speed = 0.0f;
        for (size_t i = 0; i < m_num_particles; ++i)
        {
            Particle2D* p = &(m_particles[i]);
            float2 vel = p->acc;
            double speed = vel.x * vel.x + vel.y * vel.y;
            max_speed = std::max(max_speed, speed);
        }
        max_speed = std::sqrt(max_speed);
        return max_speed;
    }

    double DomainRelaxation2DT::calc_time_step(double max_speed, double cfl, double h)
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

    void DomainRelaxation2DT::compute_domain_density()
    {
        for (uint i = 0; i < m_num_particles; ++i)
        {
            //计算域之外粒子不参与计算
            if (m_particles[i].is_outdomain)
                continue;

            int2 cell_pos = calc_grid_pos(m_particles[i].pos, m_param->cell_size);
            double h = m_param->cell_size;
            double total_density = 0;

            if (false)
            {
                Particle2D p = m_particles[i];
                float2 u = normalize(p.vel);         // 主方向
                float2 v = perpendicular(u);       // 垂直方向

                float2 offset1 = u * h;
                float2 offset2 = v * h;

                float2 p0 = p.pos;
                // 计算四边形四个点（顺时针）
                float2 quad[4];
                quad[0] = p0 - offset1 + offset2;
                quad[1] = p0 + offset1 + offset2;
                quad[2] = p0 + offset1 - offset2;
                quad[3] = p0 - offset1 - offset2;

            }

            
            {
                for (int y = -2; y <= 2; y++)
                {
                    for (int x = -2; x <= 2; x++)
                    {
                        int2 neighbor_pos = cell_pos + make_int2(x, y);
                        total_density = total_density + compute_cell_density(i, neighbor_pos, h);
                    }
                }
            }
            m_particles[i].dens = total_density;
        }
    }

    double DomainRelaxation2DT::compute_cell_density(uint index, int2 neighbor, double h)
    {
        double total_cell_density = 0.0f;
        uint grid_hash = calc_grid_hash(neighbor, m_param->grid_size);
        if (grid_hash == 0xffffffff)
            return total_cell_density;

        float2 rel_pos;
        double r;

        Particle2D* p = &(m_particles[index]);
        Particle2D* np;
        uint neighbor_index;

        np = m_cells[grid_hash].head;
        while (np != NULL)
        {
            //计算域之外粒子不参与计算
            if (np->is_outdomain)
            {
                np = np->next;
                continue;
            }
            rel_pos = np->pos - p->pos;
            r = std::sqrt(rel_pos.x * rel_pos.x + rel_pos.y * rel_pos.y);
            if (r < INF || r >= 2 * h)
            {
                np = np->next;
                continue;
            }
            total_cell_density = total_cell_density + kernel_0_adaptive(r, h);
            np = np->next;
        }
        return total_cell_density;
    }

    void DomainRelaxation2DT::compute_domain_force()
    {
        for (size_t i = 0; i < m_num_particles; ++i)
        {
            //计算域之外粒子不参与计算
            if (m_particles[i].is_outdomain)
                continue;

            int2 cell_pos = calc_grid_pos(m_particles[i].pos, m_param->cell_size);
            double h = m_param->cell_size;
            double target_density = m_param->target_density;

            float2 total_force = make_float2(0.0f, 0.0f);
            {
                for (int y = -2; y <= 2; y++)
                {
                    for (int x = -2; x <= 2; x++)
                    {
                        int2 neighbor_pos = cell_pos + make_int2(x, y);
                        total_force = total_force + compute_cell_force(i, neighbor_pos, h, target_density);
                    }
                }
            }
            m_particles[i].acc = total_force;
        }
    }

    float2 DomainRelaxation2DT::compute_cell_force(uint index, int2 neighbor, double h, double target_density)
    {
        float2 total_cell_force = make_float2(0.0f);
        uint grid_hash = calc_grid_hash(neighbor, m_param->grid_size);
        if (grid_hash == 0xffffffff)
            return total_cell_force;

        uint neighbor_index;

        Particle2D* p = &(m_particles[index]);
        Particle2D* np;

        float2 rel_pos;
        double r;
        np = m_cells[grid_hash].head;
        while (np != NULL)
        {
            if (np->is_outdomain)
            {
                np = np->next;
                continue;
            }
            rel_pos = p->pos - np->pos;
            r = std::sqrt(rel_pos.x * rel_pos.x + rel_pos.y * rel_pos.y);
            if (r < 2 * h && r > INF)
            {
                double tempitem1;
                tempitem1 = m_param->reference_pressure / (target_density * target_density)
                    + m_param->reference_pressure / (target_density * target_density);
                auto pressure_force = tempitem1 * kernel_1_adaptive(r, h) * (rel_pos / r);

                float2 viscosity_force = make_float2(0.0f, 0.0f);
                double pnorm = sqrt((p->vel.x * p->vel.x + p->vel.y * p->vel.y));
                double nnorm = sqrt((np->vel.x * np->vel.x + np->vel.y * np->vel.y));
                if (pnorm >= 0.00001f && nnorm >= 0.00001f)
                {
                    double ni = target_density * 0.1 * h * pnorm;
                    double nj = target_density * 0.1 * h * nnorm;
                    double tempitem3 = (2 * ni * nj) / (ni + nj);
                    double tempitem4 = 1.0 / (p->dens * p->dens) + 1.0 / (np->dens * np->dens);
                    float2 Vij = (p->vel - np->vel) / r;
                    viscosity_force = tempitem3 * tempitem4 * kernel_1_adaptive(r, h) * Vij;
                }
                total_cell_force = total_cell_force - pressure_force + viscosity_force;
            }
            np = np->next;
        }
        return total_cell_force;
    }

    void DomainRelaxation2DT::label_doman()
    {
        for (size_t i = 0; i < m_num_particles - m_param->num_boundary_particles; ++i)
        {
            Particle2D* p = &(m_particles[i]);
            int2 p0 = calc_bgrid_pos(p->pos, m_param->bg_cell_size);
            double dis = interpolate_dis_adaptive(p->pos, p0, m_bgrid, m_param->bg_grid_size, m_param->bg_cell_size);
            p->is_outdomain = (dis < 0.0f) ? true : false;
            if (p->is_outdomain)
            {
                p->pos = make_float2(0.0f, 0.0f);
            }
        }
    }

    void DomainRelaxation2DT::integrate_domain_velocity()
    {
        for (size_t i = 0; i < m_num_particles - m_param->num_boundary_particles; ++i)
        {
            Particle2D* p = &(m_particles[i]);
            //计算域之外粒子不参与计算
            if (p->is_outdomain)
                continue;

            if (p->dens < INF)
            {
                p->vel = p->vel;
            }
            p->vel = p->vel + p->acc * m_param->t;
            p->pos = p->pos + p->vel * m_param->t;

            if (p->pos.x < 0.0f)
            {
                p->vel.x = p->vel.x * m_param->wall_damping;
                p->pos.x = 0.0f;
            }
            if (p->pos.x >= m_param->bound_box.x)
            {
                p->vel.x = p->vel.x * m_param->wall_damping;
                p->pos.x = m_param->bound_box.x;
            }
            if (p->pos.y < 0.0f)
            {
                p->vel.y = p->vel.y * m_param->wall_damping;
                p->pos.y = 0.0f;
            }
            if (p->pos.y >= m_param->bound_box.y)
            {
                p->vel.y = p->vel.y * m_param->wall_damping;
                p->pos.y = m_param->bound_box.y;
            }
        }

    }

    double DomainRelaxation2DT::calc_avg_adj()
    {
        std::vector<uint> adj_nums(m_num_particles, 0);
        for (size_t index = 0; index < m_num_particles; ++index)
        {
            //计算域之外粒子不参与计算
            if (m_particles[index].is_outdomain)
            {
                adj_nums[index] = 6;
                continue;
            }
            uint adj_num = 0;
            float2 rel_pos;
            double r2;
            Particle2D* p = &(m_particles[index]);
            Particle2D* np;
            uint neighbor_index;

            int2 cell_pos = calc_grid_pos(m_particles[index].pos, m_param->cell_size);
            double h = m_param->cell_size;
            double h2 = h * h;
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
            adj_nums[index] = adj_num;
        }
        double sum = 0.0f;
        std::for_each(adj_nums.begin(), adj_nums.end(), [&sum](uint num) { sum += num; });
        return sum / m_num_particles;
    }
}