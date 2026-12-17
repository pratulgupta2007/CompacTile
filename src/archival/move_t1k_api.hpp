#pragma once
#include <array>
#include <cstdint>
#include <string>
#include <vector>

class MoveT1KBackend {
public:
    virtual ~MoveT1KBackend() = default;
    virtual uint64_t count(const std::string& q) const = 0;
    virtual void locate(const std::string& q, std::vector<std::array<uint32_t, 3>>& out) const = 0;
};

MoveT1KBackend* open_move_t1k(const std::string& mode, const std::string& path);
void build_move_t1k(const std::string& mode, const std::string& path, const std::vector<std::string>& runs);
