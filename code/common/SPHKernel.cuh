#ifndef SPK_KERNEL_CUH
#define SPK_KERNEL_CUH

#include <EigenUtil.h>
#include <corecrt_math_defines.h>
namespace sk
{
    inline double kernel_0_adaptive(double r, double h)
    {
        double s = r / h;
        double res = 0.0;
        double alpha = 1.0 / (3.0 * M_PI * h * h);
        if (s >= 0.0 && s <= 1.0)
        {
            res = alpha * (std::pow(s, 3) - 6 * s + 6);
        }
        else if (s > 1.0 && s <= 2.0)
        {
            res = alpha * (2 - s) * (2 - s) * (2 - s);
        }
        return res;
    }
    inline double kernel_1_adaptive(double r, double h)
    {
        double s = r / h;
        double res = 0.0;
        double alpha = 1.0 / (3.0 * M_PI * h * h);
        if (s >= 0.0 && s <= 1.0)
        {
            res = alpha * (3.0 / h) * (s * s - 2);
        }
        else if (s > 1.0 && s <= 2.0)
        {
            res = -alpha * (3.0 / h) * (2 - s) * (2 - s);
        }
        return res;
    }
}



#endif // SPK_KERNEL_H