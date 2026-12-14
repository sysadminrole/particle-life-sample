#include "simulation.hpp"

#include <cmath>
#include <iostream>

namespace {

bool close(double left, double right, double tolerance = 1.0e-12) {
    return std::abs(left - right) <= tolerance;
}

}  // namespace

bool check_determinism(const std::vector<particle_life::Particle>& first_particles,
                       const std::vector<particle_life::Particle>& second_particles) {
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

bool check_bounds(const std::vector<particle_life::Particle>& particles) {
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

bool check_checksum(double result) {
    constexpr double expected_checksum = 610659.60219911579;
    if (!std::isfinite(result) || !close(result, expected_checksum, 1.0e-6)) {
        std::cerr.precision(17);
        std::cerr << "semantic checksum changed: expected " << expected_checksum << ", got " << result
                  << '\n';
        return false;
    }
    return true;
}

double run_steps(particle_life::Simulation& first, particle_life::Simulation& second) {
    for (int step = 0; step < 20; ++step) {
        first.step();
        second.step();
    }
    return first.checksum();
}

int run_checks(particle_life::Simulation& first, particle_life::Simulation& second, double result) {
    if (!check_determinism(first.particles(), second.particles())) {
        return 1;
    }
    if (!check_bounds(first.particles())) {
        return 1;
    }
    if (!check_checksum(result)) {
        return 1;
    }
    std::cout.precision(17);
    std::cout << "deterministic checksum: " << result << '\n';
    return 0;
}

int main() {
    particle_life::Simulation first(128, 42);
    particle_life::Simulation second(128, 42);
    const double result = run_steps(first, second);
    return run_checks(first, second, result);
}
