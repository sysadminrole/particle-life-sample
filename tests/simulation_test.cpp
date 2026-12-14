#include "simulation.hpp"

#include <cmath>
#include <iostream>

namespace {

bool close(double left, double right, double tolerance = 1.0e-12) {
    return std::abs(left - right) <= tolerance;
}

}  // namespace

int verify_particles(const particle_life::Simulation& first,
                     const particle_life::Simulation& second);

int run_simulation(particle_life::Simulation& first, particle_life::Simulation& second) {
    for (int step = 0; step < 20; ++step) {
        first.step();
        second.step();
    }
    return verify_particles(first, second);
}

bool particle_matches(const particle_life::Particle& left,
                     const particle_life::Particle& right) {
    return close(left.x, right.x) && close(left.y, right.y) &&
           close(left.vx, right.vx) && close(left.vy, right.vy) &&
           left.species == right.species;
}

bool particle_in_bounds(const particle_life::Particle& particle) {
    return particle.x >= 0.0 && particle.x < particle_life::Simulation::width &&
           particle.y >= 0.0 && particle.y < particle_life::Simulation::height &&
           std::isfinite(particle.vx) && std::isfinite(particle.vy);
}

bool particle_count_mismatch(const particle_life::Simulation& first,
                             const particle_life::Simulation& second) {
    return first.particles().size() != 128 || second.particles().size() != 128;
}

int check_particles(const particle_life::Simulation& first,
                    const particle_life::Simulation& second) {
    const auto& first_particles = first.particles();
    const auto& second_particles = second.particles();
    for (std::size_t i = 0; i < first_particles.size(); ++i) {
        const auto& left = first_particles[i];
        const auto& right = second_particles[i];
        if (!particle_matches(left, right)) {
            std::cerr << "simulation is not deterministic at particle " << i << '\n';
            return 1;
        }
        if (!particle_in_bounds(left)) {
            std::cerr << "particle escaped simulation bounds at index " << i << '\n';
            return 1;
        }
    }
    return 0;
}

int verify_particles(const particle_life::Simulation& first,
                     const particle_life::Simulation& second) {
    if (particle_count_mismatch(first, second)) {
        std::cerr << "particle count changed\n";
        return 1;
    }
    return check_particles(first, second);
}

int verify_checksum(const particle_life::Simulation& first) {
    const double result = first.checksum();
    constexpr double expected_checksum = 610659.60219911579;
    if (!std::isfinite(result) || !close(result, expected_checksum, 1.0e-6)) {
        std::cerr.precision(17);
        std::cerr << "semantic checksum changed: expected " << expected_checksum << ", got " << result
                  << '\n';
        return 1;
    }

    std::cout.precision(17);
    std::cout << "deterministic checksum: " << result << '\n';
    return 0;
}

int main() {
    particle_life::Simulation first(128, 42);
    particle_life::Simulation second(128, 42);

    if (run_simulation(first, second) != 0) {
        return 1;
    }
    return verify_checksum(first);
}
