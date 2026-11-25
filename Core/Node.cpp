#include "Node.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace DGFEM {

void Node::addDofMass(int component, double value) {
    if (!activeMechDof(component)) {
        throw std::runtime_error("mass contribution targets an inactive or non-mechanical DOF");
    }
    const double total = mass_[component] + value;
    if (value < 0.0 || !std::isfinite(total)) {
        throw std::runtime_error("invalid mass or inertia contribution at node " + std::to_string(id_));
    }
    mass_[component] = total;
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

void Node::updateDisp(double dt, bool nlgeom) {
    for (int comp = 0; comp < kNDof; ++comp) {
        if (!activeMechDof(comp)) continue;
        const double halfVel = dofVelHalf(comp);
        if (nlgeom && comp >= kDofRx && halfVel != 0.0) {
            throw std::runtime_error("finite rotations require a configuration update implementation");
        }
        setMechDisp(comp, advanceDisp(dof(comp), halfVel, dt));
    }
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


