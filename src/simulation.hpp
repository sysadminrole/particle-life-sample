#pragma once

#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

namespace particle_life {

struct Particle {
    double x;
    double y;
    double vx;
    double vy;
    std::uint8_t species;
};

class Simulation {
public:
    Simulation(std::size_t particle_count, std::uint32_t seed);

    void step();

    const std::vector<Particle>& particles() const { return particles_; }
    double checksum() const;

    static constexpr double width = 160.0;
    static constexpr double height = 90.0;
    static constexpr std::size_t species_count = 5;

private:
    static double wrapped_delta(double delta, double span);
    static double wrap(double value, double span);

    void initialize_affinities(std::mt19937& rng);
    void initialize_particles(std::mt19937& rng, std::size_t particle_count);
    void compute_particle(std::size_t i);
    void apply_particle(std::size_t i);
    void accumulate_forces(std::size_t i, const Particle& particle, double& force_x, double& force_y);
    void accumulate_pair(const Particle& particle, const Particle& other, double& force_x, double& force_y);
    double interaction_strength(const Particle& particle, const Particle& other, double distance);

    std::vector<Particle> particles_;
    std::vector<double> next_vx_;
    std::vector<double> next_vy_;
    double affinity_[species_count][species_count]{};
};

}  // namespace particle_life
