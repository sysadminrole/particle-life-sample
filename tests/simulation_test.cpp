#include "simulation.hpp"

#include <cmath>
#include <iostream>
#include <vector>

namespace {

bool close(double left, double right, double tolerance = 1.0e-12) {
    return std::abs(left - right) <= tolerance;
}

}  // namespace

int check_particle_determinism(const std::vector<particle_life::Particle>& first_particles,
                               const std::vector<particle_life::Particle>& second_particles) {
    for (std::size_t i = 0; i < first_particles.size(); ++i) {
        const auto& left = first_particles[i];
        const auto& right = second_particles[i];
        if (!close(left.x, right.x) || !close(left.y, right.y) || !close(left.vx, right.vx) ||
            !close(left.vy, right.vy) || left.species != right.species) {
            std::cerr << "simulation is not deterministic at particle " << i << '\n';
            return 1;
        }
        if (left.x < 0.0 || left.x >= particle_life::Simulation::width || left.y < 0.0 ||
            left.y >= particle_life::Simulation::height || !std::isfinite(left.vx) ||
            !std::isfinite(left.vy)) {
            std::cerr << "particle escaped simulation bounds at index " << i << '\n';
            return 1;
        }
    }
    return 0;
}

int check_checksum(double result) {
    constexpr double expected_checksum = 610659.60219911579;
    if (!std::isfinite(result) || !close(result, expected_checksum, 1.0e-6)) {
        std::cerr.precision(17);
        std::cerr << "semantic checksum changed: expected " << expected_checksum << ", got " << result
                  << '\n';
        return 1;
    }
    return 0;
}

void run_steps(particle_life::Simulation& first, particle_life::Simulation& second) {
    for (int step = 0; step < 20; ++step) {
        first.step();
        second.step();
    }
}

int check_particle_count(const std::vector<particle_life::Particle>& first_particles,
                         const std::vector<particle_life::Particle>& second_particles) {
    if (first_particles.size() != 128 || second_particles.size() != 128) {
        std::cerr << "particle count changed\n";
        return 1;
    }
    return 0;
}

void print_checksum(double result) {
    std::cout.precision(17);
    std::cout << "deterministic checksum: " << result << '\n';
}

int run_determinism_checks(particle_life::Simulation& first, particle_life::Simulation& second) {
    run_steps(first, second);

    const auto& first_particles = first.particles();
    const auto& second_particles = second.particles();
    if (check_particle_count(first_particles, second_particles) != 0) {
        return 1;
    }
    if (check_particle_determinism(first_particles, second_particles) != 0) {
        return 1;
    }

    const double result = first.checksum();
    if (check_checksum(result) != 0) {
        return 1;
    }

    print_checksum(result);
    return 0;
}

int main() {
    particle_life::Simulation first(128, 42);
    particle_life::Simulation second(128, 42);
    return run_determinism_checks(first, second);
}
