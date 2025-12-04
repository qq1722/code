
#include <corecrt_math_defines.h>
#include <ParticleSystem2D.h>
#include <PMG/cpu2DT_ParticleRelaxationSystem.h>
namespace sk
{

    SPHSystem2D::SPHSystem2D()
    {
        hParam = new SPHParam2D();

        hParam->num_particles = 0;
        hParam->mass = 1.0f;

    }

    SPHSystem2D::~SPHSystem2D()
    {
        free(hMem);
        free(hParam);
    }

  
    void SPHSystem2D::relaxation_2dt_cpu()
    {
        ParticleRelaxationSystem2DT::perform_relaxation(hMem, hParam, hBGrid2D, hBoundarys, hBGridCellFlag);
    }


    void SPHSystem2D::add_particle(const float2& pos, const float2& vel, const bool& is_boundary, const bool is_feature)
    {
        Particle2D* p = &(hMem[hParam->num_particles]);

        p->pos = pos;
        p->vel = vel;
        p->acc = make_float2(0.0f, 0.0f);

        p->dens = 0.0f;
        p->pres = 0.0f;
        p->n_neigh = 0;

        p->is_boundary = is_boundary;
        p->is_feature = is_feature;
        p->is_outdomain = false;

        hParam->num_particles++;
    }

    inline cfloat frand()
    {
        return rand() / (cfloat)RAND_MAX;
    }

    void SPHSystem2D::init_particels(const std::vector<sk::cvector2d>& boundary_particels,
        const std::vector<sk::cvector2d>& indomain_particels,
        const std::vector<sk::cvector2d>& feature_particels)
    {
        size_t particels_num = boundary_particels.size()+ feature_particels.size() + indomain_particels.size();
        hMem = (Particle2D*)malloc(sizeof(Particle2D) * particels_num);
        init_indomain_particle(indomain_particels);
        init_boundary_particle(boundary_particels);
        init_feature_particle(feature_particels);
        printf("Init Particle: %u\n", hParam->num_particles);
    }

    void SPHSystem2D::init_indomain_particle(const std::vector<sk::cvector2d>& particels)
    {
        float2 pos;
        float2 vel = make_float2(0.0f, 0.0f);
        bool is_boundary = false;
        for (auto& p : particels)
        {
            pos = make_float2(p.x(), p.y());
            add_particle(pos, vel, is_boundary);
        }
    }

    void SPHSystem2D::init_boundary_particle(const std::vector<sk::cvector2d>& particels)
    {
        float2 pos;
        float2 vel = make_float2(0.0f, 0.0f);
        bool is_boundary = true;
        for (auto& p : particels)
        {
            pos = make_float2(p.x(), p.y());
            add_particle(pos, vel, is_boundary);
        }
    }

    void SPHSystem2D::init_feature_particle(const std::vector<sk::cvector2d>& particels)
    {
        float2 pos;
        float2 vel = make_float2(0.0f, 0.0f);
        bool is_boundary = true;
        bool is_feature = true;
        for (auto& p : particels)
        {
            pos = make_float2(p.x(), p.y());
            add_particle(pos, vel, is_boundary, is_feature);
        }
    }

    void SPHSystem2D::init_param(const cfloat& mesh_size, const uint& particla_num, const cfloat& target_density,
        const uint& boundary_particle_num, const uint& max_iter, std::array<uint, 2> bg_grid_size, cfloat bg_cell_size,
        const std::array<cfloat, 2> model_size)
    {
        hParam->bound_box.x = cfloat(model_size[0]);
        hParam->bound_box.y = cfloat(model_size[1]);

        hParam->h = mesh_size;
        hParam->h2 = mesh_size * mesh_size /*(mesh_size * 2) * (mesh_size * 2)*/;
        hParam->cell_size = mesh_size * 1.05f;
        hParam->mass = 1.0f;
        hParam->world_size.x = std::max(cfloat(model_size[0]), cfloat(mesh_size * 5.0));
        hParam->world_size.y = std::max(cfloat(model_size[1]), cfloat(mesh_size * 5.0));
        hParam->grid_size.x = (uint)(hParam->world_size.x / hParam->cell_size + 1);
        hParam->grid_size.y = (uint)(hParam->world_size.y / hParam->cell_size + 1);
        hParam->tot_cell = (uint)(hParam->grid_size.x) * (uint)(hParam->grid_size.y);
        hParam->alpha = 1.0 / (3.0 * M_PI * mesh_size * mesh_size);

        hParam->target_density = target_density;
        hParam->num_boundary_particles = boundary_particle_num;
        hParam->reference_pressure = 10.0;
        hParam->t = 0.01f;
        hParam->cfl = 0.50f;
        hParam->cfl_boundary = 0.30f;

        //背景网格尺寸场参数
        hParam->bg_grid_size = make_uint2(bg_grid_size[0], bg_grid_size[1]);
        hParam->bg_cell_size = bg_cell_size;
        hParam->bg_tot_cell = (uint)(bg_grid_size[0]) * (uint)(bg_grid_size[1]);

        hParam->wall_damping = 0.0f;
    }

    void SPHSystem2D::clac_worldsize()
    {
        cfloat min_x = FLT_MAX;
        cfloat min_y = FLT_MAX;
        cfloat max_x = -FLT_MAX;
        cfloat max_y = -FLT_MAX;
        for (uint i = 0; i < hParam->num_particles; ++i)
        {
            float2 pos = hMem[i].pos;
            if (pos.x < min_x)
                min_x = pos.x;
            if (pos.x > max_x)
                max_x = pos.x;
            if (pos.y < min_y)
                min_y = pos.y;
            if (pos.y > max_y)
                max_y = pos.y;
        }
        hParam->world_size.x = max_x * 1.2;
        hParam->world_size.y = max_y * 1.2;
        hParam->bound_box.x = max_x;
        hParam->bound_box.y = max_y;
    }

    void SPHSystem2D::set_bgrid(BGrid2D* bgrid, int* bgrid_cell_flag)
    {
        hBGrid2D = bgrid;
        hBGridCellFlag = bgrid_cell_flag;
    }

    void SPHSystem2D::set_boundary(const std::vector<sk::cvector2d>& boundary_particels)
    {
        uint geom_num = boundary_particels.size();
        hParam->num_geometries = geom_num;
        hBoundarys = (float2*)malloc(sizeof(float2) * geom_num);
        for (uint i = 0; i < geom_num; ++i)
        {
            hBoundarys[i] = make_float2(boundary_particels[i].x(), boundary_particels[i].y());
        }
    }
}