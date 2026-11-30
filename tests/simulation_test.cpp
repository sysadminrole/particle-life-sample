#include "simulation.hpp"

#include <cmath>
#include <iostream>

namespace {

bool close(double left, double right, double tolerance = 1.0e-12) {
    return std::abs(left - right) <= tolerance;
}

bool particle_counts_are_preserved(const particle_life::Simulation& first,
                                   const particle_life::Simulation& second) {
    if (first.particles().size() != 128 || second.particles().size() != 128) {
        std::cerr << "particle count changed\n";
        return false;
    }
    return true;
}

bool particles_are_deterministic_and_bounded(const particle_life::Simulation& first,
                                             const particle_life::Simulation& second) {
    const auto& first_particles = first.particles();
    const auto& second_particles = second.particles();
    for (std::size_t i = 0; i < first_particles.size(); ++i) {
        const auto& left = first_particles[i];
        const auto& right = second_particles[i];
        if (!close(left.x, right.x) || !close(left.y, right.y) || !close(left.vx, right.vx) ||
            !close(left.vy, right.vy) || left.species != right.species) {
            std::cerr << "simulation is not deterministic at particle " << i << '\n';
            return false;
        }
        if (left.x < 0.0 || left.x >= particle_life::Simulation::width || left.y < 0.0 ||
            left.y >= particle_life::Simulation::height || !std::isfinite(left.vx) ||
            !std::isfinite(left.vy)) {
            std::cerr << "particle escaped simulation bounds at index " << i << '\n';
            return false;
        }
    }
    return true;
}

bool checksum_is_stable(const particle_life::Simulation& simulation) {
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
    for (int step = 0; step < 20; ++step) {
        first.step();
        second.step();
    }
    if (!particle_counts_are_preserved(first, second) ||
        !particles_are_deterministic_and_bounded(first, second) || !checksum_is_stable(first)) {
        return 1;
    }
    return 0;
}
