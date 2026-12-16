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
    void initialize_affinity(std::mt19937& rng);
    void initialize_particles(std::mt19937& rng);
    void accumulate_forces();
    void accumulate_pair_forces(std::size_t i, const Particle& particle,
                                double& force_x, double& force_y);
    void update_forces(std::size_t i);
    Particle update_velocity(const Particle& particle, double force_x, double force_y) const;
    void integrate();

    static double wrapped_delta(double delta, double span);
    static double wrap(double value, double span);
    static double pair_strength(const Particle& other, double distance,
                                const double affinity_table[]);

    std::vector<Particle> particles_;
    std::vector<double> next_vx_;
    std::vector<double> next_vy_;
    double affinity_[species_count][species_count]{};
};

}  // namespace particle_life
