#include "S4R.h"

#include "../../../../../Core/Material.h"
#include "../../../../../Core/Node.h"
#include "../../../../../Core/Step.h"
#include "../../../Materials/MaterialType/ElasticMaterial.h"
#include "../../../Materials/MaterialType/PlasticMaterial.h"
#include "../../../section/ShellSection.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace DGFEM {
namespace {

using Vec = std::array<double, 3>;
constexpr double gauss = 0.57735026918962576451;
constexpr int sidePairs[4][2]{{0, 1}, {3, 2}, {0, 3}, {1, 2}};

Vec operator+(const Vec& a, const Vec& b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
Vec operator-(const Vec& a, const Vec& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
Vec operator*(double s, const Vec& a) { return {s*a[0], s*a[1], s*a[2]}; }
double dot(const Vec& a, const Vec& b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
Vec cross(const Vec& a, const Vec& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
double length(const Vec& a) { return std::hypot(a[0], a[1], a[2]); }

Vec unit(const Vec& a) {
    double norm;

    norm = length(a);
    if (!(norm > 0.) || !std::isfinite(norm)) throw std::runtime_error("degenerate S4R surface");
    return (1. / norm) * a;
}

} // namespace

S4R::S4R(int id, const std::vector<int>& nodeIds, std::string type, bool reduced)
    : ShellElement(id, std::move(type), nodeIds, 9, reduced ? kNumGaussReduced : kNumGaussFull, reduced) {
    if (nodeIds.size() != kNumNodes) throw std::invalid_argument("S4R requires exactly 4 nodes");
}

std::array<double, S4R::kNumNodes> S4R::shape(double xi, double eta) {
    return {0.25*(1.-xi)*(1.-eta), 0.25*(1.+xi)*(1.-eta),
            0.25*(1.+xi)*(1.+eta), 0.25*(1.-xi)*(1.+eta)};
}

double S4R::hourglassStiffness(double youngModulus, double thickness) const {
    return .125 * youngModulus * thickness;
}

double S4R::characteristicLength(const double* coords) const {
    double area;

    area = surfaceArea(coords);
    return std::sqrt(area);
}

void S4R::validateForceInputs(const Step& step, const TimeControl* clock) const {
    if (!clock || !topologyBound() || !integrationPointsValid() || integrationPoints().empty())
        throw std::runtime_error("S4R force evaluation requires initialized topology and material points");
    if (!step.nlgeom()) throw std::runtime_error("small-deformation S4R kinematics are not yet implemented");
}

const Material& S4R::shellMaterial(const Material* material) const {
    const ShellSection* shell;
    const PlasticMaterial* plastic;

    shell = dynamic_cast<const ShellSection*>(section());
    plastic = dynamic_cast<const PlasticMaterial*>(material);
    if (!shell || shell->composite() || !shell->orientation().empty())
        throw std::runtime_error("S4R explicit requires a homogeneous isotropic shell section");
    if (!dynamic_cast<const ElasticMaterial*>(material) && !(plastic && plastic->supportsPlaneStress()))
        throw std::runtime_error("S4R explicit requires isotropic elasticity or isotropic J2 hardening");
    if (!(material->density() > 0. && material->young() > 0. && material->poisson() > -1.
          && material->poisson() < .5) || !std::isfinite(material->young()) || !std::isfinite(material->density()))
        throw std::runtime_error("invalid density or elastic constants for S4R");
    return *material;
}

S4R::NodalVectors S4R::referenceCoordinates() const {
    NodalVectors coords;
    const Node* n;

    if (!topologyBound()) throw std::runtime_error("S4R requires bound nodes");
    for (int a = 0; a < kNumNodes; ++a) {
        n = node(a);
        coords[a] = {n->x(), n->y(), n->z()};
    }
    return coords;
}

S4R::NodalVectors S4R::currentCoordinates(const NodalVectors& reference) const {
    NodalVectors coords;
    const Node* n;
    Vec disp;

    for (int a = 0; a < kNumNodes; ++a) {
        n = node(a);
        disp = {n->dof(0), n->dof(1), n->dof(2)};
        coords[a] = reference[a] + disp;
    }
    return coords;
}

S4R::NodalVectors S4R::nodalRotations() const {
    NodalVectors rotations;
    const Node* n;

    for (int a = 0; a < kNumNodes; ++a) {
        n = node(a);
        rotations[a] = {n->dof(3), n->dof(4), n->dof(5)};
    }
    return rotations;
}

S4R::Vec S4R::interpolate(const NodalVectors& values, const NodalScalars& weights) {
    Vec result;

    result = {};
    for (int a = 0; a < kNumNodes; ++a) result = result + weights[a] * values[a];
    return result;
}

S4R::ShapeGradients S4R::naturalGradients(double xi, double eta) {
    NodalScalars dXi;
    NodalScalars dEta;

    dXi = {-.25*(1.-eta), .25*(1.-eta), .25*(1.+eta), -.25*(1.+eta)};
    dEta = {-.25*(1.-xi), -.25*(1.+xi), .25*(1.+xi), .25*(1.-xi)};
    return {dXi, dEta};
}

S4R::Tangents S4R::tangentsOf(const NodalVectors& coordinates, const ShapeGradients& derivatives) {
    Vec xi;
    Vec eta;

    xi = interpolate(coordinates, derivatives[Xi]);
    eta = interpolate(coordinates, derivatives[Eta]);
    return {xi, eta};
}

S4R::Basis S4R::tangentBasis(const Tangents& tangents) {
    Vec x;
    Vec areaVector;
    Vec normal;
    Vec y;
    double etaAlongY;

    x = unit(tangents[Xi]);
    areaVector = cross(tangents[Xi], tangents[Eta]);
    normal = unit(areaVector);
    y = cross(normal, x);
    etaAlongY = dot(y, tangents[Eta]);
    if (!(etaAlongY > 1e-12 * length(tangents[Eta])))
        throw std::runtime_error("singular S4R surface Jacobian");
    return {x, y, normal};
}

S4R::Jacobian S4R::tangentJacobian(const Tangents& tangents, const Basis& basis) {
    double xiAlongX;
    double etaAlongX;
    double etaAlongY;

    xiAlongX = length(tangents[Xi]);
    etaAlongX = dot(basis[X], tangents[Eta]);
    etaAlongY = dot(basis[Y], tangents[Eta]);
    return {xiAlongX, etaAlongX, etaAlongY};
}

S4R::ShapeGradients S4R::cartesianGradients(const ShapeGradients& derivatives, const Jacobian& jacobian) {
    ShapeGradients gradient;

    for (int a = 0; a < kNumNodes; ++a) {
        gradient[X][a] = derivatives[Xi][a] / jacobian[DxiX];
        gradient[Y][a] = (derivatives[Eta][a] - jacobian[DetaX] * gradient[X][a]) / jacobian[DetaY];
    }
    return gradient;
}

S4R::NodalVectors S4R::referenceDirectors(const NodalVectors& coordinates) {
    constexpr Plane corners[]{{-1., -1.}, {1., -1.}, {1., 1.}, {-1., 1.}};
    NodalVectors directors;
    ShapeGradients derivs;
    Tangents tangents;
    Basis basis;

    for (int a = 0; a < kNumNodes; ++a) {
        derivs = naturalGradients(corners[a][Xi], corners[a][Eta]);
        tangents = tangentsOf(coordinates, derivs);
        basis = tangentBasis(tangents);
        directors[a] = basis[Normal];
    }
    return directors;
}

S4R::Vec S4R::rotate(const Vec& value, const Vec& rotation) {
    double angle;
    Vec axis;

    angle = length(rotation);
    if (angle < 1e-10) return value + cross(rotation, value);
    axis = (1. / angle) * rotation;
    return std::cos(angle) * value + std::sin(angle) * cross(axis, value)
        + (1. - std::cos(angle)) * dot(axis, value) * axis;
}

S4R::NodalVectors S4R::currentDirectors(const NodalVectors& reference, const NodalVectors& rotations) {
    NodalVectors directors;

    for (int a = 0; a < kNumNodes; ++a) directors[a] = rotate(reference[a], rotations[a]);
    return directors;
}

void S4R::validateDirectorOrientation(const NodalVectors& directors, const Vec& normal) {
    NodalScalars weights;
    Vec center;

    weights = shape(0., 0.);
    center = interpolate(directors, weights);
    if (dot(center, normal) <= 0.)
        throw std::runtime_error("S4R midsurface orientation inverted relative to its director");
}

std::vector<S4R::Plane> S4R::thicknessRule(const ShellSection& section) {
    int count;
    std::vector<Plane> points;

    count = section.integrationPointsThroughThickness();
    points.resize(static_cast<std::size_t>(count));
    if (count == 1) {
        points[0] = {0., 2.};
    } else if (section.integrationRule() == ShellSection::IntegrationRule::Simpson) {
        double step;
        int weight;

        step = 2. / (count - 1);
        for (int i = 0; i < count; ++i) {
            weight = i == 0 || i == count - 1 ? 1 : i % 2 == 0 ? 2 : 4;
            points[i] = {-1. + step*i, step*weight/3.};
        }
    } else {
        double x;
        double slope;
        double p;
        double previous;
        double next;
        double change;
        double weight;

        for (int i = 0; i < (count + 1) / 2; ++i) {
            x = std::cos(3.141592653589793 * (i + 0.75) / (count + 0.5));
            slope = 0.;
            for (int iter = 0; iter < 30; ++iter) {
                p = x;
                previous = 1.;
                for (int k = 2; k <= count; ++k) {
                    next = ((2.*k-1.)*x*p - (k-1.)*previous) / k;
                    previous = p;
                    p = next;
                }
                slope = count * (previous - x * p) / (1. - x*x);
                change = p / slope;
                x -= change;
                if (std::abs(change) < 1e-15) break;
            }
            weight = 2. / ((1. - x*x) * slope * slope);
            points[i] = {-x, weight};
            points[count - i - 1] = {x, weight};
        }
    }
    return points;
}

double S4R::sectionHeight(const MaterialPointState& point, double thickness, double offset) {
    return thickness * (.5 * point.naturalCoords()[2] - offset);
}

S4R::Tangents S4R::layerTangents(const ShellTangents& shell, double height) {
    Vec xi;
    Vec eta;

    // Differentiate the layer map r = x + height * director.
    xi = shell[Midsurface][Xi] + height * shell[Director][Xi];
    eta = shell[Midsurface][Eta] + height * shell[Director][Eta];
    return {xi, eta};
}

// Logarithmic strain in the current tangent basis of the integration layer.
S4R::Vec S4R::surfaceLogStrain(const Jacobian& reference, const Jacobian& current) {
    double f11, f12, f22;
    double xx, yy, xy;
    double mean, dev, radius;
    double high, low, center, scale;

    f11 = current[DxiX] / reference[DxiX];
    f12 = (current[DetaX] - f11 * reference[DetaX]) / reference[DetaY];
    f22 = current[DetaY] / reference[DetaY];
    xx = f11*f11 + f12*f12;
    yy = f22*f22;
    xy = f12*f22;
    mean = .5*(xx + yy);
    dev = .5*(xx - yy);
    radius = std::hypot(dev, xy);
    if (radius <= 1e-12 * mean) return {.5*std::log(mean), .5*std::log(mean), 0.};
    high = mean + radius;
    low = (f11*f22)*(f11*f22) / high;
    center = .25 * (std::log(high) + std::log(low));
    scale = .25 * std::log(high / low) / radius;
    return {center + scale*dev, center - scale*dev, 2.*scale*xy};
}

double S4R::deformedPointThickness(const MaterialPointState& point, const Material& material,
                                  const Vec& stress, double thickness) {
    double plastThk, strain, dz;

    plastThk = point.historySize() == 5 ? point.history()[4] : 0.;
    strain = plastThk - material.poisson() * (stress[0] + stress[1]) / material.young();
    dz = .5 * thickness * point.weight() * std::exp(strain);
    if (!(dz > 0.) || !std::isfinite(dz) || !std::isfinite(length(stress)))
        throw std::runtime_error("non-finite S4R section response");
    return dz;
}

void S4R::addSectionPointLoads(const Vec& stress, const ShapeGradients& gradient, const Basis& basis,
                              const NodalVectors& directors, double volume, double height,
                              NodalLoads& loads) {
    double fx, fy;
    Vec force, moment;

    for (int a = 0; a < kNumNodes; ++a) {
        fx = stress[0]*gradient[X][a] + stress[2]*gradient[Y][a];
        fy = stress[2]*gradient[X][a] + stress[1]*gradient[Y][a];
        force = volume * (fx * basis[X] + fy * basis[Y]);
        // The layer displacement variation gives the moment about the midsurface.
        moment = height * cross(directors[a], force);
        loads[Force][a] = loads[Force][a] + force;
        loads[Moment][a] = loads[Moment][a] + moment;
    }
}

double S4R::integrateSection(const Material& material, const ShellTangents& reference,
                             const ShellTangents& current, const Vec& normal, const NodalVectors& directors,
                             double referenceThickness, NodalLoads& loads) const {
    // curThick 是当前构形各厚度积分点的厚度贡献之和。
    double offset, curThick;
    ShapeGradients derivs, gradient;
    double height, dz, detJ, volume;
    Tangents tangents, refTan;
    Basis basis, refBasis;
    Jacobian jacobian, refJac;
    Vec strain, stress;

    offset = static_cast<const ShellSection*>(section())->offset();
    derivs = naturalGradients();
    curThick = 0.;
    for (MaterialPointState* point : integrationPoints()) {
        height = sectionHeight(*point, referenceThickness, offset);
        tangents = layerTangents(current, height);
        basis = tangentBasis(tangents);
        if (dot(basis[Normal], normal) <= 0.)
            throw std::runtime_error("S4R thickness layer inverted relative to its midsurface");

        refTan = layerTangents(reference, height);
        refBasis = tangentBasis(refTan);
        refJac = tangentJacobian(refTan, refBasis);
        jacobian = tangentJacobian(tangents, basis);
        strain = surfaceLogStrain(refJac, jacobian);

        // Material dispatch updates the history of this section point.
        stress = material.computeStress(strain, *point);
        dz = deformedPointThickness(*point, material, stress, referenceThickness);
        detJ = jacobian[DxiX] * jacobian[DetaY];
        volume = reducedGaussWeight() * detJ * dz;
        gradient = cartesianGradients(derivs, jacobian);
        addSectionPointLoads(stress, gradient, basis, directors, volume, height, loads);

        curThick += dz;
        point->setDetJ(detJ);
    }
    return curThick;
}

double S4R::shearModulus(const Material& material) {
    return material.young() / (2. * (1. + material.poisson()));
}

S4R::Plane S4R::shearAtCenter(const NodalVectors& coordinates, const NodalVectors& directors,
                             const Jacobian& jacobian) {
    Plane covariant;
    int a, b;
    Vec side, dirSum;
    double gx, gy;

    covariant = {};
    for (int edge = 0; edge < 4; ++edge) {
        a = sidePairs[edge][0];
        b = sidePairs[edge][1];
        side = coordinates[b] - coordinates[a];
        dirSum = directors[a] + directors[b];
        covariant[edge / 2] += .125 * dot(side, dirSum);
    }
    gx = covariant[Xi] / jacobian[DxiX];
    gy = (covariant[Eta] - jacobian[DetaX] * gx) / jacobian[DetaY];
    return {gx, gy};
}

S4R::NodalLoads S4R::transverseShearLoads(const NodalVectors& coordinates, const NodalVectors& directors,
                                        const Jacobian& jacobian, const Plane& shear, double stiffness) {
    NodalLoads loads;
    double eta, coeff;
    Plane flux;
    int a, b;
    Vec derivative, side;

    eta = stiffness * shear[Y] / jacobian[DetaY];
    flux = {(stiffness * shear[X] - jacobian[DetaX] * eta) / jacobian[DxiX], eta};
    loads = {};
    for (int edge = 0; edge < 4; ++edge) {
        a = sidePairs[edge][0];
        b = sidePairs[edge][1];
        coeff = .125 * flux[edge / 2];
        derivative = coeff * (directors[a] + directors[b]);
        side = coordinates[b] - coordinates[a];
        loads[Force][a] = loads[Force][a] - derivative;
        loads[Force][b] = loads[Force][b] + derivative;
        loads[Moment][a] = loads[Moment][a] + coeff * cross(directors[a], side);
        loads[Moment][b] = loads[Moment][b] + coeff * cross(directors[b], side);
    }
    return loads;
}

S4R::NodalLoads S4R::hourglassLoads(const NodalVectors& reference, const NodalVectors& current,
                                   const NodalVectors& directors, const Basis& referenceBasis,
                                   const Basis& currentBasis, const ShapeGradients& referenceGradient,
                                   double scale, double area, double thickness) const {
    NodalLoads loads;
    NodalScalars mode;
    Vec affine, initial, residual, normal, force, dirMode;
    double affineX, affineY;
    double span, k, bendK;

    if (!hourglassControl()) return {};

    // Remove affine motion before penalizing the alternating nodal mode.
    mode = {1., -1., 1., -1.};
    affine = interpolate(reference, mode);
    affineX = dot(affine, referenceBasis[X]);
    affineY = dot(affine, referenceBasis[Y]);
    for (int a = 0; a < kNumNodes; ++a)
        mode[a] -= affineX*referenceGradient[X][a] + affineY*referenceGradient[Y][a];

    initial = interpolate(reference, mode);
    residual = interpolate(current, mode) - dot(initial, referenceBasis[Normal])*currentBasis[Normal];
    normal = dot(residual, currentBasis[Normal])*currentBasis[Normal];
    span = std::sqrt(area);
    k = .05 * scale / (span * span);
    force = k*(residual - normal) + (k * thickness*thickness / (span*span))*normal;
    dirMode = interpolate(directors, mode);
    bendK = k * thickness*thickness / 12.;
    for (int a = 0; a < kNumNodes; ++a) {
        loads[Force][a] = mode[a]*force;
        loads[Moment][a] = (mode[a] * bendK) * cross(directors[a], dirMode);
    }
    return loads;
}

S4R::NodalLoads S4R::drillingLoads(const NodalVectors& rotations, const Basis& referenceBasis,
                                  const Basis& currentBasis, const ShapeGradients& currentGradient,
                                  double scale) {
    NodalLoads loads;
    double sumMoment, angle, moment;
    Vec axis;

    sumMoment = 0.;
    for (int a = 0; a < kNumNodes; ++a) {
        axis = rotate(referenceBasis[X], rotations[a]);
        angle = std::atan2(dot(axis, currentBasis[Y]), dot(axis, currentBasis[X]));
        moment = .001 * scale * angle;
        loads[Moment][a] = moment * currentBasis[Normal];
        sumMoment += moment;
    }
    for (int a = 0; a < kNumNodes; ++a)
        loads[Force][a] = -(sumMoment * currentGradient[X][a]) * currentBasis[Y];
    return loads;
}

void S4R::assembleNodalLoads(const NodalLoads& section, const NodalLoads& shear,
                             const NodalLoads& hourglass, const NodalLoads& drilling) const {
    Vec force, moment;
    Node* n;

    for (int a = 0; a < kNumNodes; ++a) {
        force = section[Force][a] + shear[Force][a] + hourglass[Force][a] + drilling[Force][a];
        moment = section[Moment][a] + shear[Moment][a] + hourglass[Moment][a] + drilling[Moment][a];
        n = node(a);
        for (int c = 0; c < Node::kNDofTrans; ++c) {
            n->addIntForce(c, force[c]);
            n->addIntForce(c + Node::kNDofTrans, moment[c]);
        }
    }
}

void S4R::initializeIntegrationPoints(const Material& mat) {
    const ShellSection* shell;
    std::vector<Plane> rule;
    NodalVectors coords, directors;
    ShapeGradients derivs;
    Tangents midsurface, dirTan, tangents;
    ShellTangents reference;
    double thickness, offset, height;
    MaterialPointState* point;
    Basis basis;
    Jacobian jacobian;

    shell = dynamic_cast<const ShellSection*>(section());
    if (!reducedIntegration() || !shell || shell->composite()) {
        ShellElement::initializeIntegrationPoints(mat);
        return;
    }
    rule = thicknessRule(*shell);
    coords = referenceCoordinates();
    directors = referenceDirectors(coords);
    derivs = naturalGradients();
    midsurface = tangentsOf(coords, derivs);
    dirTan = tangentsOf(directors, derivs);
    reference = {midsurface, dirTan};
    thickness = sectionThickness();
    offset = shell->offset();
    allocateIntegrationPoints(mat, rule.size());
    for (std::size_t g = 0; g < rule.size(); ++g) {
        point = integrationPoints()[g];
        point->setNaturalCoords(0., 0., rule[g][0]);
        point->setWeight(rule[g][1]);
        height = sectionHeight(*point, thickness, offset);
        tangents = layerTangents(reference, height);
        basis = tangentBasis(tangents);
        jacobian = tangentJacobian(tangents, basis);
        point->setDetJ(jacobian[DxiX] * jacobian[DetaY]);
    }
}

std::vector<double> S4R::explicitMass(const ElementDofLayout& layout, const Material* material) const {
    double density, offset, thickness, measure;
    NodalVectors reference;
    NodalScalars mass, inertia, shapeVals;
    ShapeGradients derivs;
    Tangents tangents;
    Vec areaVector;
    std::vector<double> result;

    density = shellMaterial(material).density();
    reference = referenceCoordinates();
    offset = static_cast<const ShellSection*>(section())->offset();
    mass = {};
    inertia = {};
    for (double xi : {-gauss, gauss}) {
        for (double eta : {-gauss, gauss}) {
            derivs = naturalGradients(xi, eta);
            tangents = tangentsOf(reference, derivs);
            areaVector = cross(tangents[Xi], tangents[Eta]);
            thickness = thicknessAt(xi, eta);
            measure = density * length(areaVector) * thickness;
            shapeVals = shape(xi, eta);
            for (int a = 0; a < kNumNodes; ++a) {
                mass[a] += measure * shapeVals[a];
                inertia[a] += measure * shapeVals[a] * thickness*thickness * (1./12. + offset*offset);
            }
        }
    }
    result.reserve(layout.entries.size());
    for (const auto& entry : layout.entries)
        result.push_back(entry.component < Node::kNDofTrans ? mass[entry.nodeIndex] : inertia[entry.nodeIndex]);
    return result;
}

std::array<std::array<double, 3>, 2> S4R::stressBasis(int sectionPoint) const {
    const MaterialPointState* point;
    NodalVectors reference, coords, rotations, refDirs, directors;
    ShapeGradients derivs;
    Tangents midsurface, dirTan, tangents;
    ShellTangents current;
    const ShellSection* shell;
    double thickness, height;
    Basis basis;

    point = sectionPoint < 0 ? nullptr : integrationPoint(sectionPoint);
    if (!point) throw std::out_of_range("S4R section point is out of range");
    reference = referenceCoordinates();
    coords = currentCoordinates(reference);
    rotations = nodalRotations();
    refDirs = referenceDirectors(reference);
    directors = currentDirectors(refDirs, rotations);
    derivs = naturalGradients();
    midsurface = tangentsOf(coords, derivs);
    dirTan = tangentsOf(directors, derivs);
    current = {midsurface, dirTan};
    shell = static_cast<const ShellSection*>(section());
    thickness = sectionThickness();
    height = sectionHeight(*point, thickness, shell->offset());
    tangents = layerTangents(current, height);
    basis = tangentBasis(tangents);
    return {basis[X], basis[Y]};
}

double S4R::getTimeInc() const {
    const Section* shell;
    const Material* secMat;
    const Material* material;
    NodalVectors reference, coords;
    ShapeGradients derivs;
    Tangents curTan, refTan;
    Basis curBasis, refBasis;
    Jacobian curJac, refJac;
    double edge, span, nu, speed;
    double curDetJ, refDetJ, areaRatio, thickness;

    shell = section();
    secMat = shell ? shell->material() : nullptr;
    material = &shellMaterial(secMat);
    reference = referenceCoordinates();
    coords = currentCoordinates(reference);
    derivs = naturalGradients();
    curTan = tangentsOf(coords, derivs);
    refTan = tangentsOf(reference, derivs);
    curBasis = tangentBasis(curTan);
    refBasis = tangentBasis(refTan);
    curJac = tangentJacobian(curTan, curBasis);
    refJac = tangentJacobian(refTan, refBasis);
    edge = 0.;
    for (int a = 0; a < kNumNodes; ++a) edge = std::max(edge, length(coords[(a + 1) % kNumNodes] - coords[a]));
    span = 4. * curJac[DxiX] * curJac[DetaY] / edge;
    nu = material->poisson();
    speed = std::sqrt(material->young() * (1. - nu)
                      / ((1. + nu) * (1. - 2. * nu) * material->density()));
    // Rotational inertia and transverse shear supply a thickness-controlled limit.
    curDetJ = curJac[DxiX] * curJac[DetaY];
    refDetJ = refJac[DxiX] * refJac[DetaY];
    areaRatio = curDetJ / refDetJ;
    thickness = sectionThickness();
    return .5 * std::min(span, thickness / std::max(1., areaRatio)) / speed;
}

void S4R::getIntForce(const Step& step, TimeControl* clock) const {
    const Section* shell;
    const Material* secMat;
    const Material* material;
    double refThick, curThick;
    // ref 表示参考构形，cur 表示当前构形，dir 表示壳的厚度方向。
    NodalVectors reference, current, rotations, refDirs, directors;
    ShapeGradients derivs, refGrad, curGrad;
    Tangents refTan, curTan;
    Tangents refDirTan, curDirTan;
    Basis refBasis, curBasis;
    Jacobian refJac, curJac;
    ShellTangents refShell, curShell;
    double detJ, area, shear, shearK, stabScale;
    Plane refShear, curShear, shearStr;
    NodalLoads secLoads, shearLoads, hourglass, drilling;

    validateForceInputs(step, clock);

    shell = section();
    secMat = shell ? shell->material() : nullptr;
    material = &shellMaterial(secMat);
    refThick = sectionThickness();

    reference = referenceCoordinates();
    current = currentCoordinates(reference);
    rotations = nodalRotations();
    derivs = naturalGradients();
    refTan = tangentsOf(reference, derivs);
    curTan = tangentsOf(current, derivs);
    refBasis = tangentBasis(refTan);
    curBasis = tangentBasis(curTan);
    refJac = tangentJacobian(refTan, refBasis);
    curJac = tangentJacobian(curTan, curBasis);
    refDirs = referenceDirectors(reference);
    directors = currentDirectors(refDirs, rotations);
    validateDirectorOrientation(directors, curBasis[Normal]);

    refDirTan = tangentsOf(refDirs, derivs);
    curDirTan = tangentsOf(directors, derivs);
    refShell = {refTan, refDirTan};
    curShell = {curTan, curDirTan};
    secLoads = {};
    curThick = integrateSection(*material, refShell, curShell, curBasis[Normal],
                                        directors, refThick, secLoads);

    detJ = curJac[DxiX] * curJac[DetaY];
    area = reducedGaussWeight() * detJ;
    shear = shearModulus(*material);
    refShear = shearAtCenter(reference, refDirs, refJac);
    curShear = shearAtCenter(current, directors, curJac);
    shearStr = {curShear[X] - refShear[X], curShear[Y] - refShear[Y]};
    shearK = (5./6.) * shear * curThick * area;
    shearLoads = transverseShearLoads(current, directors, curJac, shearStr, shearK);

    refGrad = cartesianGradients(derivs, refJac);
    curGrad = cartesianGradients(derivs, curJac);
    stabScale = shear * curThick * area;
    hourglass = hourglassLoads(reference, current, directors, refBasis, curBasis,
                               refGrad, stabScale, area, curThick);
    drilling = drillingLoads(rotations, refBasis, curBasis, curGrad, stabScale);

    assembleNodalLoads(secLoads, shearLoads, hourglass, drilling);
}

} // namespace DGFEM
