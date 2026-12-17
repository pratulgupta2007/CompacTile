#pragma once
#include <array>
#include <cstdint>
#include <string>
#include <vector>
using Tuple=std::array<uint32_t,3>;
class MoveBackend{
public:
 virtual ~MoveBackend()=default;
 virtual void lookup(const std::string&,unsigned,std::vector<Tuple>&) const=0;
 virtual uint64_t count(const std::string&) const=0;
};
MoveBackend* open_move(const std::string&,const std::string&);
void build_move(const std::string&,const std::string&,const std::vector<std::string>&);
