#include "simulation.hpp"

#include <cmath>
#include <iostream>

namespace {

bool close(double left, double right, double tolerance = 1.0e-12) {
    return std::abs(left - right) <= tolerance;
}

void run_steps(particle_life::Simulation& first, particle_life::Simulation& second) {
    for (int step = 0; step < 20; ++step) {
        first.step();
        second.step();
    }
}

bool verify_particle_count(const particle_life::Simulation& first,
                           const particle_life::Simulation& second) {
    if (first.particles().size() == 128 && second.particles().size() == 128) {
        return true;
    }
    std::cerr << "particle count changed\n";
    return false;
}

bool verify_particle(const particle_life::Particle& left, const particle_life::Particle& right,
                     std::size_t index) {
    if (!close(left.x, right.x) || !close(left.y, right.y) || !close(left.vx, right.vx) ||
        !close(left.vy, right.vy) || left.species != right.species) {
        std::cerr << "simulation is not deterministic at particle " << index << '\n';
        return false;
    }
    if (left.x < 0.0 || left.x >= particle_life::Simulation::width || left.y < 0.0 ||
        left.y >= particle_life::Simulation::height || !std::isfinite(left.vx) ||
        !std::isfinite(left.vy)) {
        std::cerr << "particle escaped simulation bounds at index " << index << '\n';
        return false;
    }
    return true;
}

bool verify_particles(const particle_life::Simulation& first,
                      const particle_life::Simulation& second) {
    const auto& first_particles = first.particles();
    const auto& second_particles = second.particles();
    for (std::size_t i = 0; i < first_particles.size(); ++i) {
        if (!verify_particle(first_particles[i], second_particles[i], i)) {
            return false;
        }
    }
    return true;
}

bool verify_checksum(const particle_life::Simulation& simulation) {
    const double result = simulation.checksum();
    constexpr double expected_checksum = 610659.60219911579;
    if (std::isfinite(result) && close(result, expected_checksum, 1.0e-6)) {
        return true;
    }
    std::cerr.precision(17);
    std::cerr << "semantic checksum changed: expected " << expected_checksum << ", got " << result
              << '\n';
    return false;
}

void report_checksum(const particle_life::Simulation& simulation) {
    std::cout.precision(17);
    std::cout << "deterministic checksum: " << simulation.checksum() << '\n';
}

}  // namespace

int main() {
    particle_life::Simulation first(128, 42);
    particle_life::Simulation second(128, 42);
    run_steps(first, second);
    if (!verify_particle_count(first, second) || !verify_particles(first, second) ||
        !verify_checksum(first)) {
        return 1;
    }
    report_checksum(first);
    return 0;
}
