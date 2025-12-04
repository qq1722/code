


#include "ParticleMethod.h"

int main()
{
    sk::ParticleMethod pm;
    pm.ReadModelData("D:/data/particlemethod/Curve/circle.dat");
    pm.SetSimulationParameters();
    pm.Perform();

}