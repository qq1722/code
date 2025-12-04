

#include <common/Foundation.cuh>

namespace sk
{
    void closest_point_to_polygon(std::vector<cvector2d>& input, const std::vector<cvector2d>& polygon)
    {
        uint num_polygon = polygon.size();
        float2* poly = (float2*)malloc(num_polygon * sizeof(float2));
        for (uint i = 0; i < num_polygon; ++i) 
        {
            poly[i] = make_float2(polygon[i].x(), polygon[i].y());
        }

        uint num_input = input.size();
        float2 p;
        for (uint i = 0; i < num_input; ++i)
        {
            p = make_float2(input[i].x(), input[i].y());;
            float2 closest = closest_point_to_polygon(p, poly, num_polygon);
            input[i] = cvector2d(closest.x, closest.y);
        }
        free(poly);
    }
}