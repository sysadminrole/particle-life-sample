#include "simulation.hpp"

#include <cmath>
#include <iostream>

namespace {

bool close(double left, double right, double tolerance = 1.0e-12) {
    return std::abs(left - right) <= tolerance;
}

void run_simulations(particle_life::Simulation& first, particle_life::Simulation& second) {
    for (int step = 0; step < 20; ++step) {
        first.step();
        second.step();
    }
}

bool particle_is_deterministic(const particle_life::Particle& left,
                               const particle_life::Particle& right, std::size_t index) {
    if (close(left.x, right.x) && close(left.y, right.y) && close(left.vx, right.vx) &&
        close(left.vy, right.vy) && left.species == right.species) {
        return true;
    }
    std::cerr << "simulation is not deterministic at particle " << index << '\n';
    return false;
}

bool particle_is_in_bounds(const particle_life::Particle& particle, std::size_t index) {
    if (particle.x >= 0.0 && particle.x < particle_life::Simulation::width && particle.y >= 0.0 &&
        particle.y < particle_life::Simulation::height && std::isfinite(particle.vx) &&
        std::isfinite(particle.vy)) {
        return true;
    }
    std::cerr << "particle escaped simulation bounds at index " << index << '\n';
    return false;
}

bool particles_are_valid(const particle_life::Simulation& first,
                         const particle_life::Simulation& second) {
    const auto& first_particles = first.particles();
    const auto& second_particles = second.particles();
    if (first_particles.size() != 128 || second_particles.size() != 128) {
        std::cerr << "particle count changed\n";
        return false;
    }
    for (std::size_t i = 0; i < first_particles.size(); ++i) {
        if (!particle_is_deterministic(first_particles[i], second_particles[i], i) ||
            !particle_is_in_bounds(first_particles[i], i)) {
            return false;
        }
    }
    return true;
}

bool checksum_is_valid(double result) {
    constexpr double expected_checksum = 610659.60219911579;
    if (std::isfinite(result) && close(result, expected_checksum, 1.0e-6)) {
        return true;
    }
    std::cerr.precision(17);
    std::cerr << "semantic checksum changed: expected " << expected_checksum << ", got " << result << '\n';
    return false;
}

void report_checksum(double result) {
    std::cout.precision(17);
    std::cout << "deterministic checksum: " << result << '\n';
}

}  // namespace

int main() {
    particle_life::Simulation first(128, 42);
    particle_life::Simulation second(128, 42);
    run_simulations(first, second);
    if (!particles_are_valid(first, second)) {
        return 1;
    }
    const double result = first.checksum();
    if (!checksum_is_valid(result)) {
        return 1;
    }
    report_checksum(result);
    return 0;
}
