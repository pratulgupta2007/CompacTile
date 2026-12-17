#include "move_api.hpp"
#include <move_r/move_r.hpp>
#include <algorithm>
#include <fstream>
#include <memory>
#include <stdexcept>
using namespace std;
template<auto support> struct Locator:MoveBackend {
 move_r<support> index;
 vector<uint32_t> starts,pages;
 Locator(const string& path){
  ifstream in(path,ios::binary);in.exceptions(ios::badbit|ios::failbit);index.load(in);
  ifstream bounds(path+".bounds",ios::binary|ios::ate);bounds.exceptions(ios::badbit|ios::failbit);
  starts.resize(size_t(bounds.tellg())/4);bounds.seekg(0);bounds.read((char*)starts.data(),starts.size()*4);
  for(uint64_t offset=0;offset<starts.back();offset+=256)
   pages.push_back(uint32_t(upper_bound(starts.begin(),starts.end(),offset)-starts.begin()-1));
 }
 void lookup(const string& query,unsigned strand,vector<Tuple>& out)const override{
  index.locate(query,[&](uint64_t,uint64_t pos){
   auto id=pages[pos>>8];while(starts[id+1]<=pos)++id;
   out.push_back({id,uint32_t(pos-starts[id]),strand});
  });
 }
 uint64_t count(const string& query)const override{
  return index.count(query);
 }
};
MoveBackend* open_move(const string& mode,const string& path){
 if(mode=="move")return new Locator<_locate_move>(path);
 if(mode=="rlz")return new Locator<_locate_rlzsa>(path);
 throw runtime_error("unknown mode");
}
template<auto support> void make_index(string& text,const string& path){
 move_r<support> index(text,{.num_threads=1});
 ofstream out(path,ios::binary);out.exceptions(ios::badbit|ios::failbit);index.serialize(out);
}
void build_move(const string& mode,const string& path,const vector<string>& refs){
 vector<uint32_t> starts;string text;
 for(auto& s:refs){if(text.size()+s.size()+1>=UINT32_MAX)throw runtime_error("panel too large");
  starts.push_back(text.size());text+=s;text+='|';}
 starts.push_back(text.size());
 ofstream out(path+".bounds",ios::binary);out.exceptions(ios::badbit|ios::failbit);out.write((const char*)starts.data(),starts.size()*4);out.close();
 if(mode=="move")make_index<_locate_move>(text,path);else if(mode=="rlz")make_index<_locate_rlzsa>(text,path);else throw runtime_error("mode");
}
