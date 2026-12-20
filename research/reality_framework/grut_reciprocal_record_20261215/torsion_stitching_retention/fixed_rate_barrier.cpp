#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

constexpr double attempt_rate = .1;
constexpr int bucket_count = 21;

class Draws {
    std::mt19937_64 random;
public:
    explicit Draws(std::uint64_t seed) : random(seed) {}
    double uniform() { return static_cast<double>(random() >> 11) * 0x1.0p-53; }
    double waiting(double rate) { return -std::log1p(-uniform()) / rate; }
};

class Tiles {
    const int width, volume;
    const double cost, attraction, repair;
    std::vector<std::array<int,6>> behind;
    std::vector<int> flipped, adjacent, stock, member_position;
    std::array<std::vector<int>,bucket_count> members;
    std::array<double,bucket_count> jump{};
    Draws rng;
    int active = 0;
    double energy = 0;

    int index(int x, int y, int z) const {
        return ((x + width) % width * width + (y + width) % width) * width + (z + width) % width;
    }

    int bucket(int tile) const {
        if (!flipped[tile]) return adjacent[tile];
        return (stock[tile] > 0 && repair > 0. ? 14 : 7) + adjacent[tile];
    }

    void insert(int tile) {
        auto &queue = members[bucket(tile)];
        member_position[tile] = static_cast<int>(queue.size());
        queue.push_back(tile);
    }

    void erase(int tile) {
        auto &queue = members[bucket(tile)];
        int at = member_position[tile];
        assert(queue[at] == tile);
        queue[at] = queue.back();
        member_position[queue.back()] = at;
        queue.pop_back();
    }

    bool cube_contains(int tile) const {
        const int x = tile / (width * width), y = (tile / width) % width, z = tile % width;
        for (int bx = x - 1; bx <= x; ++bx) {
            for (int by = y - 1; by <= y; ++by) {
                for (int bz = z - 1; bz <= z; ++bz) {
                    bool filled = true;
                    for (int i = 0; i < 2 && filled; ++i)
                        for (int j = 0; j < 2 && filled; ++j)
                            for (int k = 0; k < 2 && filled; ++k)
                                filled = flipped[index(bx + i, by + j, bz + k)] != 0;
                    if (filled) return true;
                }
            }
        }
        return false;
    }

    void inspect() const {
        int counted = 0, pairs = 0, in_buckets = 0;
        for (const auto &queue : members) in_buckets += static_cast<int>(queue.size());
        assert(in_buckets == volume);
        for (int tile = 0; tile < volume; ++tile) {
            int near = 0;
            for (int next : behind[tile]) near += flipped[next];
            assert(near == adjacent[tile] && members[bucket(tile)][member_position[tile]] == tile);
            counted += flipped[tile];
            pairs += flipped[tile] * near;
        }
        assert(counted == active && std::abs(energy - cost * counted + attraction * pairs / 2) < 1e-7);
    }

public:
    Tiles(int side, double delta, double coupling, double heal, int capacity, std::uint64_t seed)
        : width(side), volume(side*side*side), cost(delta), attraction(coupling), repair(heal),
        behind(volume), flipped(volume), adjacent(volume), stock(volume,capacity),
        member_position(volume), rng(seed) {
        assert(width >= 4 && cost >= 0. && attraction >= 0. && repair >= 0. && capacity >= 0);
        for (int x = 0; x < width; ++x)
            for (int y = 0; y < width; ++y)
                for (int z = 0; z < width; ++z) {
                    const int tile = index(x,y,z);
                    behind[tile] = {index(x-1,y,z), index(x+1,y,z), index(x,y-1,z),
                                    index(x,y+1,z), index(x,y,z-1), index(x,y,z+1)};
                    insert(tile);
                }
        for (int k = 0; k <= 6; ++k) {
            const double step = cost - attraction * k;
            jump[k] = attempt_rate * std::exp(-std::max(0.,step));
            jump[k + 7] = attempt_rate * std::exp(-std::max(0.,-step));
            jump[k + 14] = jump[k + 7] + repair;
        }
    }

    void run(double horizon) {
        const int limit = (3 * 64 * volume) / 700;
        double time = 0., first_loss = -1., first_cube = -1., minimum_work = 0.;
        int spent = 0, max_active = 0, events = 0, simultaneous_pairs = 0;
        while (true) {
            std::array<double,bucket_count> levels{};
            double total = 0.;
            for (int tag = 0; tag < bucket_count; ++tag) {
                total += members[tag].size() * jump[tag];
                levels[tag] = total;
            }
            const double wait = rng.waiting(total);
            if (time + wait > horizon) break;
            time += wait;
            const double ticket = rng.uniform() * total;
            const int group = static_cast<int>(std::upper_bound(levels.begin(), levels.end(), ticket)
                                               - levels.begin());
            assert(group < bucket_count && !members[group].empty());
            const int tile = members[group][static_cast<std::size_t>(rng.uniform() * members[group].size())];
            const bool was_flipped = flipped[tile];
            const int change = was_flipped ? -1 : 1;
            const double upward = change * (cost - attraction * adjacent[tile]);
            const bool paid = group >= 14 && rng.uniform() * jump[group] < repair;

            erase(tile);
            if (paid) {
                assert(was_flipped && stock[tile] > 0);
                --stock[tile];
                ++spent;
                minimum_work += std::max(0., upward);
            }
            flipped[tile] ^= 1;
            energy += upward;
            active += change;
            insert(tile);
            for (int neighbor : behind[tile]) {
                erase(neighbor);
                adjacent[neighbor] += change;
                insert(neighbor);
            }
            if (first_loss < 0. && active > limit) first_loss = time;
            if (first_cube < 0. && !was_flipped && cube_contains(tile)) first_cube = time;
            if (!was_flipped && adjacent[tile] > 0) ++simultaneous_pairs;
            max_active = std::max(max_active,active);
            ++events;
        }
        inspect();
        std::cout << first_loss << ' ' << first_cube << ' ' << active << ' ' << max_active << ' '
                  << spent << ' ' << minimum_work << ' ' << events << ' ' << simultaneous_pairs << '\n';
    }
};

int main(int argc, char **argv) {
    if (argc != 9) return 2;
    const int side = std::stoi(argv[1]), count = std::stoi(argv[2]);
    const double delta = std::stod(argv[3]), attraction = std::stod(argv[4]);
    const double heal = std::stod(argv[5]), horizon = std::stod(argv[7]);
    const int stock = std::stoi(argv[6]);
    const auto seed = std::stoull(argv[8]);
    std::cout << std::setprecision(17);
    for (int path = 0; path < count; ++path)
        Tiles(side/4,delta,attraction,heal,stock,seed + static_cast<std::uint64_t>(path)*89471).run(horizon);
}
