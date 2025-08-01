#include "libgcm/rheology/correctors/MaxwellViscosityCorrector.hpp"
#include "libgcm/rheology/Plasticity.hpp"
#include "libgcm/node/CalcNode.hpp"
#include "libgcm/Logging.hpp"
#include "libgcm/mesh/Mesh.hpp"

using namespace gcm;

void MaxwellViscosityCorrector::correctNodeState(ICalcNode& node, Mesh& mesh, const MaterialPtr& material, float time_step)
{
    auto props = material->getPlasticityProperties();
    real maxwellTau = props[PLASTICITY_TYPE_MAXWELL][PLASTICITY_PROP_MAXWELL_TAU];

    real factor = time_step / maxwellTau;

    //std::cout << node.stress[5] << std::endl;
    real oldSxx = node.sxx;
    real oldSyy = node.syy;
    real oldSzz = node.szz;

    real oldSxy = node.sxy;
    real oldSxz = node.sxz;
    real oldSyz = node.syz;

    // Diagonal
    node.stress[0] -= node.stress[0] * factor;
    node.stress[3] -= node.stress[3] * factor;
    node.stress[5] -= node.stress[5] * factor;

    // Non-diagonal
    node.stress[1] -= node.stress[1] * factor;
    node.stress[2] -= node.stress[2] * factor;
    node.stress[4] -= node.stress[4] * factor;

    real newSxx = node.sxx;
    real newSyy = node.syy;
    real newSzz = node.szz;

    real newSxy = node.sxy;
    real newSxz = node.sxz;
    real newSyz = node.syz;

    // Calculate δE (Energy)
    {
        real la = node.getMaterial()->getLa();
        real mu = node.getMaterial()->getMu();

        real K = la + 2./3. * mu;
        real Y = 9 * K * (la - K) / (la - 3 * K);
        
#if 1
        real dE = (oldSxx * oldSxx - newSxx * newSxx + oldSyy * oldSyy - newSyy * newSyy + oldSzz * oldSzz - newSzz * newSzz) / (2 * Y) +
                (oldSxy * oldSxy - newSxy * newSxy + oldSxz * oldSxz - newSxz * newSxz + oldSyz * oldSyz - newSyz * newSyz) / (2 * mu);
        // std::cerr << factor << " : " << dE << std::endl;
#endif
        
//        if (dE)
 //           LOG_ERROR("de = " << dE);
        node.setEnergy(node.getEnergy() + dE);
        // node.setDamageMeasure(1 - factor);
    }

    //std::cout << node.stress[5] << std::endl;
}
