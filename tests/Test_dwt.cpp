/*
 * Test_dwt.cpp, part of Hadrons (https://github.com/aportelli/Hadrons)
 *
 * Copyright (C) 2015 - 2023
 *
 * Author: Antonin Portelli <antonin.portelli@me.com>
 *
 * Hadrons is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 2 of the License, or
 * (at your option) any later version.
 *
 * Hadrons is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with Hadrons.  If not, see <http://www.gnu.org/licenses/>.
 *
 * See the full license in the file "LICENSE" in the top level distribution
 * directory.
 */

/*  END LEGAL */

#include <Hadrons/Environment.hpp>
#include <Hadrons/DWT.hpp>
#include <Hadrons/Global.hpp>

using namespace Grid;
using namespace Hadrons;

typedef LatticeComplexD             ScalarField;
typedef LatticeColourVectorD        ColourField;
typedef GIMPL                       GImpl;
typedef typename GImpl::GaugeField  GaugeField;
typedef typename GImpl::LinkField   GaugeLinkField;

// reconstruction and energy tolerances are relative to the norm of the input
// field, gauge invariance and unit-gauge tolerances are relative to the norm
// of each component (which can be much larger than the input for biorthogonal
// filters)
constexpr double recTolerance    = 1e-26;
constexpr double energyTolerance = 1e-13;
constexpr double invTolerance    = 1e-11;
constexpr double covTolerance    = 1e-24;
constexpr unsigned int maxLevel  = 3;

void check(const std::string &what, const double value, const double tolerance)
{
    std::ios_base::fmtflags f(std::cout.flags());
    std::cout << std::scientific;
    std::cout.precision(3);
    LOG(Message) << what << ": " << value << " (tolerance " << tolerance << ")" << std::endl;
    std::cout.flags(f);
    if (value < tolerance)
    {
        LOG(Message) << "PASSED" << std::endl;
    }
    else
    {
        LOG(Message) << "FAILED" << std::endl;
        LOG(Error) << "DWT test failed" << std::endl;
        exit(EXIT_FAILURE);
    }
}

// |a - b|^2/|ref|^2
template <typename Field>
double relDiff2(const Field &a, const Field &b, const Field &ref)
{
    Field diff(a.Grid());

    diff = a - b;

    return norm2(diff)/norm2(ref);
}

// total norm of a multi-level transform: high components at every level
// and low component at the coarsest level
template <typename Field>
double wtNorm2(const LatticeWt<Field> &wt, const unsigned int nl)
{
    double n2 = norm2(wt(nl - 1, 0));

    for (unsigned int l = 0; l < nl; ++l)
    for (unsigned int j = 1; j < wt(l).size(); ++j)
    {
        n2 += norm2(wt(l, j));
    }

    return n2;
}

// orthogonal wavelets have synthesis filters equal to the reversed analysis ones
bool isOrthogonal(const DwtFilter &f)
{
    for (unsigned int k = 0; k < f.fwdL.size(); ++k)
    {
        if (fabs(f.fwdL[k] - f.bwdL[f.bwdL.size() - 1 - k]) > 1e-10)
        {
            return false;
        }
    }

    return true;
}

// number of levels (up to maxLevel) the lattice can accommodate for a filter
unsigned int levels(const DwtFilter &f, GridBase *g)
{
    auto         dim = g->FullDimensions();
    unsigned int l = 0, size = 0, minDim = dim[0];

    for (auto &filter: {f.fwdL, f.fwdH, f.bwdL, f.bwdH})
    {
        size = std::max(size, static_cast<unsigned int>(filter.size()));
    }
    for (unsigned int mu = 1; mu < dim.size(); ++mu)
    {
        minDim = std::min(minDim, static_cast<unsigned int>(dim[mu]));
    }
    while ((l < maxLevel) and (minDim >= size) and (minDim % 2 == 0))
    {
        ++l;
        minDim /= 2;
    }

    return l;
}

int main(int argc, char *argv[])
{
    Grid_init(&argc, &argv);

    auto           &env  = Environment::getInstance();
    GridBase       *grid = env.getGrid<vComplex>();
    auto           &rng  = *env.get4dRng();
    unsigned int   nd    = grid->Nd(), cFactor = 1;
    ScalarField    phi(grid), rec(grid);
    ColourField    psi(grid), psiG(grid), psiRec(grid);
    GaugeField     U(grid), Ug(grid), unit(grid);
    GaugeLinkField g(grid);

    for (unsigned int mu = 0; mu < nd; ++mu)
    {
        cFactor *= 2;
    }
    rng.SeedUniqueString("dwt-test");
    random(rng, phi);
    random(rng, psi);
    SU<Nc>::HotConfiguration(rng, U);
    SU<Nc>::ColdConfiguration(unit);
    Ug = U;
    SU<Nc>::RandomGaugeTransform<GImpl>(rng, Ug, g);
    psiG = g*psi;
    for (auto &fp: DwtFilters::fromName)
    {
        const std::string                      &name = fp.first;
        const DwtFilter                        &f    = *fp.second;
        unsigned int                           nl    = levels(f, grid);
        std::vector<std::shared_ptr<GridBase>> gLevelObj;
        std::vector<GridBase *>                gLevel;

        if (nl == 0)
        {
            LOG(Warning) << "lattice too small for filter '" << name
                         << "', skipping (use a larger --grid)" << std::endl;
            continue;
        }
        LOG(Message) << "============ Filter '" << name << "' (" << nl
                     << " level(s), " << (isOrthogonal(f) ? "orthogonal" : "biorthogonal")
                     << ")" << std::endl;
        gLevel.push_back(grid);
        for (unsigned int l = 1; l <= nl; ++l)
        {
            gLevelObj.emplace_back(Dwt<ScalarField>::coarsenGrid(gLevel[l - 1]));
            gLevel.push_back(gLevelObj.back().get());
        }

        // standard DWT, multi-level
        Dwt<ScalarField>       dwt(gLevel, f, nl);
        LatticeWt<ScalarField> wt(gLevel, nl);

        dwt.forward(wt, phi);
        dwt.backward(rec, wt);
        check("multi-level reconstruction", relDiff2(rec, phi, phi), recTolerance);
        if (isOrthogonal(f))
        {
            check("multi-level energy", fabs(wtNorm2(wt, nl)/norm2(phi) - 1.), energyTolerance);
        }

        // standard DWT, single-level
        std::vector<ScalarField> wt1(cFactor, gLevel[1]);

        dwt.forward(wt1, phi);
        dwt.backward(rec, wt1);
        check("single-level reconstruction", relDiff2(rec, phi, phi), recTolerance);

        // standard DWT, low-level interface in direction 0
        std::shared_ptr<GridBase> gX(Dwt<ScalarField>::downsampleGrid(grid, 0));
        ScalarField               phiL(gX.get()), phiH(gX.get());

        dwt.forwardOp(phiL, phiH, phi, f.fwdL, f.fwdH, 0);
        dwt.backwardOp(rec, phiL, phiH, f.bwdL, f.bwdH, 0);
        check("direction 0 reconstruction", relDiff2(rec, phi, phi), recTolerance);

        // covariant DWT, multi-level
        CovariantDwt<ColourField, GImpl> cdwt(gLevel, f, U, nl);
        LatticeWt<ColourField>           cwt(gLevel, nl);

        cdwt.forward(cwt, psi);
        cdwt.backward(psiRec, cwt);
        check("covariant multi-level reconstruction", relDiff2(psiRec, psi, psi), recTolerance);
        if (isOrthogonal(f))
        {
            check("covariant multi-level energy", fabs(wtNorm2(cwt, nl)/norm2(psi) - 1.), energyTolerance);
        }

        // covariant DWT, gauge invariance of the component norms
        CovariantDwt<ColourField, GImpl> cdwtG(gLevel, f, Ug, nl);
        LatticeWt<ColourField>           cwtG(gLevel, nl);
        double                           maxDiff = 0.;

        cdwtG.forward(cwtG, psiG);
        for (unsigned int l = 0; l < nl; ++l)
        for (unsigned int j = 0; j < cwt(l).size(); ++j)
        {
            double n2 = norm2(cwt(l, j));

            maxDiff = std::max(maxDiff, fabs(norm2(cwtG(l, j)) - n2)/n2);
        }
        check("covariant component norms gauge invariance", maxDiff, invTolerance);

        // covariant DWT with unit gauge field against standard DWT
        CovariantDwt<ColourField, GImpl> cdwtUnit(gLevel, f, unit, nl);
        Dwt<ColourField>                 dwtFree(gLevel, f, nl);
        LatticeWt<ColourField>           cwtUnit(gLevel, nl), wtFree(gLevel, nl);

        maxDiff = 0.;
        cdwtUnit.forward(cwtUnit, psi);
        dwtFree.forward(wtFree, psi);
        for (unsigned int l = 0; l < nl; ++l)
        for (unsigned int j = 0; j < cwt(l).size(); ++j)
        {
            maxDiff = std::max(maxDiff, relDiff2(cwtUnit(l, j), wtFree(l, j), wtFree(l, j)));
        }
        check("covariant DWT with unit gauge vs. standard DWT", maxDiff, covTolerance);
    }
    Grid_finalize();

    return EXIT_SUCCESS;
}
