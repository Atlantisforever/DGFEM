#include "Node.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace DGFEM {

void Node::addDofMass(int component, double value) {
    sumMass(mass_, component, value);
}

void Node::sumMass(Mass& mass, int comp, double val) const {
    if (!meshActive() || !activeMechDof(comp)) {
        throw std::runtime_error("mass contribution targets an inactive or non-mechanical DOF");
    }
    const double total = mass[comp] + val;
    if (val < 0.0 || !std::isfinite(total)) {
        throw std::runtime_error("invalid mass or inertia contribution at node " + std::to_string(id_));
    }
    mass[comp] = total;
}

void Node::clearForce() noexcept {
    intForces_.fill(0.0);
    extForces_.fill(0.0);
    dampForces_.fill(0.0);
    for (int comp = 0; comp < kNDof; ++comp) {
        sumForce(comp);
    }
}

void Node::setDofForces(int comp, const DofForce& force) noexcept {
    intForces_[comp] = force.internal;
    extForces_[comp] = force.external;
    dampForces_[comp] = force.damping;
    sumForce(comp);
}

void Node::sumForce(int comp) noexcept {
    forces_[comp] = extForces_[comp] - intForces_[comp] - dampForces_[comp];
}

void Node::addIntForce(int comp, double force) {
    if (!activeMechDof(comp)) {
        throw std::runtime_error("internal force targets an inactive or non-mechanical DOF");
    }
    double& internal = intForces_[comp];
    const double total = internal + force;
    if (!std::isfinite(total)) {
        throw std::runtime_error("non-finite internal force at node " + std::to_string(id_));
    }
    internal = total;
    sumForce(comp);
}

void Node::addExtForce(int comp, double force) {
    if (!activeMechDof(comp))
        throw std::runtime_error("external force targets an inactive or non-mechanical DOF");
    const double total = extForces_[comp] + force;
    if (!std::isfinite(total))
        throw std::runtime_error("non-finite external force at node " + std::to_string(id_));
    extForces_[comp] = total;
    sumForce(comp);
}

void Node::addDampForce(int comp, double force) {
    if (!activeMechDof(comp)) {
        throw std::runtime_error("damping force targets an inactive or non-mechanical DOF");
    }
    const double total = dampForces_[comp] + force;
    if (!std::isfinite(total)) {
        throw std::runtime_error("non-finite damping force at node " + std::to_string(id_));
    }
    dampForces_[comp] = total;
    sumForce(comp);
}

double Node::forceAccel(int comp) const {
    const double mass = dofMass(comp);
    if (mass <= 0.0) {
        throw std::runtime_error("missing positive mass or inertia at global DOF " +
                                 std::to_string(globalDof(comp)));
    }
    const double value = dofForce(comp) / mass;
    if (!std::isfinite(value)) {
        throw std::runtime_error("non-finite acceleration at global DOF " +
                                 std::to_string(globalDof(comp)));
    }
    return value;
}

double Node::accelFromVel(double oldVel, double newVel, double dt) noexcept {
    return (newVel - oldVel) / dt;
}

double Node::advanceVel(double velocity, double acceleration, double dt) noexcept {
    return velocity + dt * acceleration;
}

void Node::updateHalfVel(double halfDt) {
    // Box 6.1 第 5 步。用整步速度和加速度计算半步速度。
    for (int comp = 0; comp < kNDof; ++comp) {
        if (!activeMechDof(comp)) continue;
        setHalfVel(comp, advanceVel(dofVel(comp), dofAccel(comp), halfDt));
    }
}

void Node::setHalfVel(int comp, double vel) {
    if (!activeMechDof(comp) || !std::isfinite(vel)) {
        throw std::runtime_error("invalid half-step velocity at node " + std::to_string(id_));
    }
    setDofVelHalf(comp, vel);
}

double Node::advanceDisp(double disp, double halfVel, double dt) noexcept {
    return disp + dt * halfVel;
}

namespace {
using RotationVector = std::array<double, 3>;

struct Quaternion {
    double scalar;
    RotationVector vector;
};

Quaternion rotationQuaternion(const RotationVector& rotation) {
    const double angle = std::hypot(rotation[0], rotation[1], rotation[2]);
    const double scale = angle < 1e-12 ? .5 : std::sin(.5 * angle) / angle;
    return {std::cos(.5 * angle), {scale * rotation[0], scale * rotation[1], scale * rotation[2]}};
}

RotationVector composeRotation(const RotationVector& previous, const RotationVector& increment) {
    // Angular velocity is expressed in the global frame, so the increment multiplies on the left.
    const Quaternion q = rotationQuaternion(previous), p = rotationQuaternion(increment);
    const auto& a = p.vector;
    const auto& b = q.vector;
    const double scalar = p.scalar * q.scalar - (a[0]*b[0] + a[1]*b[1] + a[2]*b[2]);
    RotationVector vector{p.scalar*b[0] + q.scalar*a[0] + a[1]*b[2] - a[2]*b[1],
                          p.scalar*b[1] + q.scalar*a[1] + a[2]*b[0] - a[0]*b[2],
                          p.scalar*b[2] + q.scalar*a[2] + a[0]*b[1] - a[1]*b[0]};
    const double norm = std::hypot(vector[0], vector[1], vector[2]);
    const double sign = scalar < 0. ? -1. : 1.;
    const double scale = sign * (norm < 1e-12 ? 2. : 2. * std::atan2(norm, std::abs(scalar)) / norm);
    for (double& component : vector) component *= scale;
    return vector;
}
}

void Node::updateDisp(double dt, bool nlgeom) {
    const int additive = nlgeom ? kNDofTrans : kNDof;
    for (int comp = 0; comp < additive; ++comp) {
        if (!activeMechDof(comp)) continue;
        setMechDisp(comp, advanceDisp(dof(comp), dofVelHalf(comp), dt));
    }
    if (!nlgeom) return;

    RotationVector previous{}, increment{};
    for (int c = 0; c < kNDofRot; ++c) {
        if (!activeMechDof(kDofRx + c)) continue;
        previous[c] = rot(c);
        increment[c] = dt * angVelHalf(c);
    }
    if (increment == RotationVector{}) return;
    if (!activeMechDof(kDofRx) || !activeMechDof(kDofRy) || !activeMechDof(kDofRz))
        throw std::runtime_error("finite rotations require all three rotational DOFs at node " + std::to_string(id_));
    const RotationVector next = composeRotation(previous, increment);
    for (int c = 0; c < kNDofRot; ++c) setMechDisp(kDofRx + c, next[c]);
}

void Node::setMechDisp(int comp, double disp) {
    if (!activeMechDof(comp) || !std::isfinite(disp)) {
        throw std::runtime_error("invalid displacement at node " + std::to_string(id_));
    }
    setDof(comp, disp);
}

std::vector<double> Node::coords() const {
    return std::vector<double>(xyz_.begin(), xyz_.end());
}

void Node::setCoords(double x, double y, double z) {
    xyz_ = {x, y, z};
}

void Node::setInputCoordinates(double x, double y, double z) {
    inputCoordinates_ = {x, y, z};
    setCoords(x, y, z);
}

void Node::setNodalThickness(double thickness) {
    if (!std::isfinite(thickness) || thickness <= 0.0)
        throw std::invalid_argument("Nodal thickness must be finite and positive");
    nodalThickness_ = thickness;
}

std::array<double, Node::kNDof> Node::dispArray() const {
    std::array<double, kNDof> out{};
    for (int i = 0; i < kNDof; ++i) out[static_cast<size_t>(i)] = disp_[static_cast<size_t>(i)];
    return out;
}

std::array<double, Node::kNDof> Node::velArray() const {
    std::array<double, kNDof> out{};
    for (int i = 0; i < kNDof; ++i) out[static_cast<size_t>(i)] = vel_[static_cast<size_t>(i)];
    return out;
}

std::array<double, Node::kNDof> Node::velHalfArray() const {
    std::array<double, kNDof> out{};
    for (int i = 0; i < kNDof; ++i)
        out[static_cast<size_t>(i)] = velHalf_[static_cast<size_t>(i)];
    return out;
}

std::array<double, Node::kNDof> Node::accelArray() const {
    std::array<double, kNDof> out{};
    for (int i = 0; i < kNDof; ++i) out[static_cast<size_t>(i)] = accel_[static_cast<size_t>(i)];
    return out;
}

void Node::addElement(Element* e) {
    if (!e) return;
    if (std::find(elements_.begin(), elements_.end(), e) == elements_.end())
        elements_.push_back(e);
}

void Node::removeElement(Element* e) {
    elements_.erase(std::remove(elements_.begin(), elements_.end(), e), elements_.end());
}

bool Node::isConnectedTo(const Element* e) const {
    return std::find(elements_.begin(), elements_.end(), e) != elements_.end();
}

} // namespace DGFEM


