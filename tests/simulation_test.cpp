#include "simulation.hpp"

#include <cmath>
#include <iostream>

namespace {

bool close(double left, double right, double tolerance = 1.0e-12) {
    return std::abs(left - right) <= tolerance;
}

}  // namespace

void advance(particle_life::Simulation& first, particle_life::Simulation& second) {
    for (int step = 0; step < 20; ++step) {
        first.step();
        second.step();
    }
}

bool verify_determinism(const particle_life::Simulation& first,
                        const particle_life::Simulation& second) {
    const auto& first_particles = first.particles();
    const auto& second_particles = second.particles();
    if (first_particles.size() != 128 || second_particles.size() != 128) {
        std::cerr << "particle count changed\n";
        return false;
    }
    for (std::size_t i = 0; i < first_particles.size(); ++i) {
        const auto& left = first_particles[i];
        const auto& right = second_particles[i];
        if (!close(left.x, right.x) || !close(left.y, right.y) || !close(left.vx, right.vx) ||
            !close(left.vy, right.vy) || left.species != right.species) {
            std::cerr << "simulation is not deterministic at particle " << i << '\n';
            return false;
        }
    }
    return true;
}

bool verify_bounds(const particle_life::Simulation& simulation) {
    const auto& particles = simulation.particles();
    for (std::size_t i = 0; i < particles.size(); ++i) {
        const auto& particle = particles[i];
        if (particle.x < 0.0 || particle.x >= particle_life::Simulation::width || particle.y < 0.0 ||
            particle.y >= particle_life::Simulation::height || !std::isfinite(particle.vx) ||
            !std::isfinite(particle.vy)) {
            std::cerr << "particle escaped simulation bounds at index " << i << '\n';
            return false;
        }
    }
    return true;
}

bool verify_checksum(const particle_life::Simulation& simulation) {
    const double result = simulation.checksum();
    constexpr double expected_checksum = 610659.60219911579;
    if (!std::isfinite(result) || !close(result, expected_checksum, 1.0e-6)) {
        std::cerr.precision(17);
        std::cerr << "semantic checksum changed: expected " << expected_checksum << ", got " << result
                  << '\n';
        return false;
    }
    std::cout.precision(17);
    std::cout << "deterministic checksum: " << result << '\n';
    return true;
}

}  // namespace

int main() {
    particle_life::Simulation first(128, 42);
    particle_life::Simulation second(128, 42);
    advance(first, second);
    return verify_determinism(first, second) && verify_bounds(first) && verify_checksum(first) ? 0 : 1;
}
