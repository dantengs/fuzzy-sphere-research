#pragma once
#include "common.hpp"
#include <filesystem>
#include <optional>

namespace dqcp {
namespace fs = std::filesystem;
inline constexpr int implementation_revision=4;
std::vector<uint8_t> field_digest(const std::vector<double>&);
std::string hash_file(const fs::path&);
Inputs read_arrays(const fs::path&);
Config configuration(const Inputs&);
std::string identifier(const Inputs&, const std::string&);
class Journal {
    fs::path dir;
    std::string binding, attempt, problem, run, input, binary, library, mode_name, parent="none";
    int lock=-1, generation=0;
    std::vector<int> good;
    std::string manifest(int number,int sweep,int measurements,const std::string& sum) const;
public:
    Journal(const fs::path& root, const Inputs&, const std::string& hash,
            const fs::path& blas, const std::string& mode, const std::string& attempt_id);
    Journal(const Journal&)=delete;
    ~Journal();
    std::optional<Inputs> load();
    void publish(Inputs& data,int sweep,int measurements);
    void failed_measurement(const Inputs& fixed,int sweep,const std::string& reason) const;
};
} // namespace dqcp
