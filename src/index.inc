#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <memory>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <vector>
#include <stdexcept>
using namespace std;
using U=uint32_t;using V=uint64_t;using Hit=array<U,3>;
extern "C" {void* pf2_open(const char*);void pf2_close(void*);void query_both(const void*,const char*,void*,void(*)(void*,size_t,size_t,bool));}

double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
U base4(char c){switch(c){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:throw runtime_error("non-ACGT base in sequence");}}
U code(string_view s){U v=0;for(char c:s)v=v*4+base4(c);return v;}
U rev(U v,U k=15){U r=0;for(U i=0;i<k;i++){r=r*4+(3-(v&3));v>>=2;}return r;}
string rc(string s){reverse(s.begin(),s.end());for(char& c:s)c="TGCA"[base4(c)];return s;}
U mix(U x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;return x^(x>>16);}
template<class T> void put(ostream& f,const T& x){f.write((const char*)&x,sizeof x);}
template<class T> void get(istream& f,T& x){f.read((char*)&x,sizeof x);}
template<class T> void dump(ostream& f,const vector<T>& v){put(f,V(v.size()));f.write((const char*)v.data(),v.size()*sizeof(T));}
template<class T> void take(istream& f,vector<T>& v){V n;get(f,n);v.resize(n);f.read((char*)v.data(),n*sizeof(T));}
struct Tile{string seq;U owned=0;vector<array<U,2>> occ;};
struct PackedWords {
 U width=0;
 vector<V> words;
 void allocate(size_t n,U bits){
  width=bits;
  words.assign((V(n)*bits+63)/64+1,0);
 }
 void set(size_t i,U value){
  V bit=V(i)*width;size_t pos=bit/64;unsigned shift=bit%64;
  words[pos]|=V(value)<<shift;
  if(shift+width>64)words[pos+1]|=V(value)>>(64-shift);
 }
 U at(size_t i)const{
  V bit=V(i)*width;size_t pos=bit/64;unsigned shift=bit%64;
  V result=words[pos]>>shift;
  if(shift+width>64)result|=words[pos+1]<<(64-shift);
  return U(result&((V(1)<<width)-1));
 }
 void save(ostream& f)const{put(f,width);dump(f,words);}
 void load(istream& f){get(f,width);take(f,words);}
};

static vector<U> content_counts(const vector<string>& refs){
 vector<U> result;
 for(const string& s:refs){
  U start=0,k=0,count=0;
  for(U end=1;end<=s.size();++end){
   k=((k<<2)|base4(s[end-1]))&0x3fffffff;
   U n=end-start;
   if(end==s.size()||n==512||(n>=64&&mix(k)%128==0)){++count;start=end;}
  }
  result.push_back(count);
 }
 return result;
}

struct Index{
 int rule=0,stride=0;
    U seed_length=15, minimum=32, modulus=16, maximum=256, clmt_s=16, clmt_r=23;
    bool sync_closed=false;
    static void split_long_span(string_view s, U a, U b, U M, vector<U>& out){
        if(b-a<=M)return;
        U len=b-a, mid;
        if((len&1u)==0) mid=a+(len>>1);
        else{
            string_view sub=s.substr(a,len);
            bool fwd_smaller=false;
            for(U i=0;i<len;++i){
                U f=base4(sub[i]), r=3u^base4(sub[len-1-i]);
                if(f!=r){fwd_smaller=(f<r);break;}
            }
            mid=fwd_smaller?(a+(len>>1)):(a+(len>>1)+1);
        }
        split_long_span(s,a,mid,M,out);
        out.push_back(mid);
        split_long_span(s,mid,b,M,out);
    }
    vector<U> clmt_cuts(string_view s)const{
        if(clmt_s==0||(clmt_s&1u)||clmt_s>16)throw runtime_error("clmt_s must be even in [2,16]");
        U N=U(s.size()), h=(seed_length-1)/2, sh=clmt_s/2;
        if(N<seed_length)return {};
        vector<U> cuts;cuts.push_back(h);
        if(N>=clmt_s){
            U num_gaps=N-clmt_s+1;
            vector<U> hashes(num_gaps);
            U fw=0, rcw=0, shift_top=2*(clmt_s-1), fw_mask=(clmt_s==16)?~U(0):((U(1)<<(2*clmt_s))-1u);
            for(U idx=0;idx<N;++idx){
                U b=base4(s[idx]);
                fw=((fw<<2)|b)&fw_mask;
                rcw=(rcw>>2)|((3u^b)<<shift_top);
                if(idx+1>=clmt_s) hashes[idx+1-clmt_s]=mix(min(fw,rcw));
            }
            if(sync_closed){
                U Wwin=clmt_r;
                if(Wwin>=2 && num_gaps>=Wwin){
                    deque<U> dq;
                    for(U right=0;right<num_gaps;++right){
                        while(!dq.empty() && hashes[dq.back()]>hashes[right]) dq.pop_back();
                        dq.push_back(right);
                        if(right+1>=Wwin){
                            U left=right+1-Wwin;
                            while(dq.front()<left) dq.pop_front();
                            if(dq.size()==1 || hashes[dq[1]]>hashes[dq.front()]){
                                U mpos=dq.front();
                                if(mpos==left || mpos==right){
                                    U gap_pos=mpos+sh;
                                    if(gap_pos>h && gap_pos<N-h) cuts.push_back(gap_pos);
                                }
                            }
                        }
                    }
                    sort(cuts.begin(),cuts.end());
                    cuts.erase(unique(cuts.begin(),cuts.end()),cuts.end());
                }
            }else if(num_gaps>2*clmt_r){
                U Wwin=2*clmt_r+1;
                deque<U> dq;
                for(U right=0;right<num_gaps;++right){
                    while(!dq.empty() && hashes[dq.back()]>hashes[right]) dq.pop_back();
                    dq.push_back(right);
                    if(right+1>=Wwin){
                        U left=right+1-Wwin;
                        while(dq.front()<left) dq.pop_front();
                        U center=left+clmt_r;
                        if(dq.front()==center && (dq.size()==1 || hashes[dq[1]]>hashes[center])){
                            U gap_pos=center+sh;
                            if(gap_pos>h && gap_pos<N-h) cuts.push_back(gap_pos);
                        }
                    }
                }
            }
        }
        cuts.push_back(N-h);
        vector<U> final_cuts;final_cuts.push_back(cuts[0]);
        for(size_t i=0;i+1<cuts.size();++i){
            split_long_span(s,cuts[i],cuts[i+1],maximum,final_cuts);
            final_cuts.push_back(cuts[i+1]);
        }
        return final_cuts;
    }
    PackedWords run_ids, positions;
    vector<U> slot_prefix, slot_pages;
    void make_pages(){
        slot_pages.clear();
        for(V s=0;s<slot_prefix.back();s+=64)
            slot_pages.push_back(U(upper_bound(slot_prefix.begin(),slot_prefix.end(),s)-slot_prefix.begin()-1));
    }
    static U bits(U v){U n=0;while(v){++n;v>>=1;}return n;}
    void encode_origins(){
        if(rule==1){
            if(!stride || slot_prefix.empty() || slot_prefix.back()!=origins.size())
                throw runtime_error("slot construction");
            make_pages();positions.allocate(origins.size(),bits(slot_prefix.back()-1));
            for(size_t i=0;i<origins.size();++i){
                auto [id,off]=origins[i];
                if(off%stride)throw runtime_error("off-grid regular origin");
                auto slot=slot_prefix.at(id)+off/stride;
                if(slot>=slot_prefix.at(id+1))throw runtime_error("slot outside run");
                positions.set(i,slot);
            }
        }else{
            U max_id=0,max_off=0;
            for(auto [id,off]:origins){max_id=max(max_id,id);max_off=max(max_off,off);}
            run_ids.allocate(origins.size(),bits(max_id));positions.allocate(origins.size(),bits(max_off));
            for(size_t i=0;i<origins.size();++i){run_ids.set(i,origins[i][0]);positions.set(i,origins[i][1]);}
        }
        vector<array<U,2>>().swap(origins);
    }
    array<U,2> origin_at(U j)const{
        if(rule!=1)return {run_ids.at(j),positions.at(j)};
        U slot=positions.at(j);
        U id=slot_pages[slot>>6];while(slot_prefix[id+1]<=slot)++id;
        return {id,(slot-slot_prefix[id])*U(stride)};
    }
    U window=4,layout=2;
    vector<U> bases_begin,origins_begin,valid_starts;
    vector<V> dna;
    vector<array<U,2>> origins;
    vector<U> heavy;
    vector<V> direct;
    vector<U> group_keys, group_starts, group_addresses;
    void group_direct(){
        if(direct.empty())return;
        size_t groups=1;
        for(size_t i=1;i<direct.size();++i)
            groups+=(direct[i]>>32)!=(direct[i-1]>>32);
        // Three vector lengths and a final sentinel versus one vector length.
        if(direct.size()>UINT32_MAX || 24+4ULL*(2*groups+1+direct.size())>=8+8ULL*direct.size())return;
        group_keys.reserve(groups);group_starts.reserve(groups+1);group_addresses.reserve(direct.size());
        for(V posting:direct){
            U key=U(posting>>32);
            if(group_keys.empty() || group_keys.back()!=key){
                group_keys.push_back(key);
                group_starts.push_back(U(group_addresses.size()));
            }
            group_addresses.push_back(U(posting));
        }
        group_starts.push_back(U(group_addresses.size()));
        vector<V>().swap(direct);
    }

    pair<U,U> minimizer(U word) const {
        const U mask=(U(1)<<(2*(seed_length+1-window)))-1;
        U phase=0,anchor=(word>>(2*(window-1)))&mask;
        U best=mix(anchor);
        for(U i=1;i<window;++i){
            U next=(word>>(2*(window-1-i)))&mask,rank=mix(next);
            if(rank<best){phase=i;anchor=next;best=rank;}
        }
        return {anchor,phase};
    }
    void pack_sequences(){
        V total=0;
        for(const auto& t:tiles){
            if(total+t.owned+seed_length-1>UINT32_MAX || origins.size()+t.occ.size()>UINT32_MAX)
                throw runtime_error("flat tile offset overflow");
            bases_begin.push_back(U(total));
            origins_begin.push_back(U(origins.size()));
            origins.insert(origins.end(),t.occ.begin(),t.occ.end());
            U n=min<size_t>(t.owned+seed_length-1,t.seq.size());
            valid_starts.push_back(n<seed_length?0:n-seed_length+1);
            dna.resize((total+n+31)/32+1);
            for(U j=0;j<n;++j){
                V at=total+j;
                dna[at/32]|=V(base4(t.seq[j]))<<(62-2*(at%32));
            }
            total+=n;
        }
        origins_begin.push_back(U(origins.size()));
    }
    U word_at(U id,U pos)const{
        V at=V(bases_begin[id])+pos;
        unsigned shift=2*(at%32);
        V word=dna[at/32]<<shift;
        if(shift>64-2*seed_length)word|=dna[at/32+1]>>(64-shift);
        return U(word>>(64-2*seed_length));
    }
    void make_postings(){
        pack_sequences();
        if(tiles.size()>=(1u<<22))throw runtime_error("10-bit packed tile address overflow");
        for(U id=0;id<tiles.size();++id){
            U n=valid_starts[id];if(n==0)continue;
            U previous=UINT32_MAX;
            for(U x=0;x<n;++x){
                auto [key,phase]=minimizer(word_at(id,x));U pos=x+phase;
                if(pos>=1024)throw runtime_error("10-bit tile pos overflow");
                if(pos!=previous)post.push_back((V(key)<<32)|(id<<10)|pos);
                previous=pos;
            }
        }
        sort(post.begin(),post.end());
        if(layout==2){
            size_t dest=0;
            for(size_t i=0;i<post.size();){
                size_t end=i+1;U anchor=post[i]>>32;
                while(end<post.size() && U(post[end]>>32)==anchor)++end;
                if(end-i>64)heavy.push_back(anchor);
                else for(size_t j=i;j<end;++j)post[dest++]=post[j];
                i=end;
            }
            post.resize(dest);
            for(U id=0;id<tiles.size();++id)for(U x=0;x<valid_starts[id];++x){
                U full=word_at(id,x);
                if(binary_search(heavy.begin(),heavy.end(),minimizer(full).first)){
                    if(x>=1024)throw runtime_error("10-bit tile pos overflow");
                    direct.push_back((V(full)<<32)|(id<<10)|x);
                }
            }
            sort(direct.begin(),direct.end());
        }
        vector<Tile>().swap(tiles);
    }
    void project(U id,U x,U strand,vector<Hit>& out)const{
        U vt=valid_starts[id];
        for(U j=origins_begin[id];j<origins_begin[id+1];++j){
#if ORIGINS
            auto o=origins[j];
#else
            auto o=origin_at(j);
#endif
            if(rule==3){
                U off=o[1]>>1, is_rc=o[1]&1u;
                out.push_back({o[0],is_rc?(off+vt-1-x):(off+x),strand^is_rc});
            }else{
                out.push_back({o[0],o[1]+x,strand});
            }
        }
    }
    V count_origins(U full)const{
        auto [anchor,phase]=minimizer(full);
        V total=0;
        if(layout==2 && binary_search(heavy.begin(),heavy.end(),anchor)){
            if(!group_keys.empty()){
                auto it=lower_bound(group_keys.begin(),group_keys.end(),full);
                if(it==group_keys.end() || *it!=full)return 0;
                size_t g=size_t(it-group_keys.begin());
                for(U i=group_starts[g];i<group_starts[g+1];++i){
                    U id=group_addresses[i]>>10;
                    total+=origins_begin[id+1]-origins_begin[id];
                }
                return total;
            }
            for(auto i=lower_bound(direct.begin(),direct.end(),V(full)<<32);
                i!=direct.end() && U(*i>>32)==full;++i){
                U id=U(*i)>>10;
                total+=origins_begin[id+1]-origins_begin[id];
            }
            return total;
        }
        U bucket=anchor>>lows.width;
        U desired=anchor&((U(1)<<lows.width)-1);
        U lo=offsets[bucket],end=offsets[bucket+1],hi=end;
        while(lo<hi){U mid=lo+(hi-lo)/2;if(lows.at(mid)<desired)lo=mid+1;else hi=mid;}
        while(lo<end && lows.at(lo)==desired){
#if ADDRESSES
            U addr=native_addresses[lo++],id=addr>>10,pos=addr&1023;
#else
            U addr=addresses.at(lo++),id=addr>>light_pos_bits,pos=addr&((U(1)<<light_pos_bits)-1);
#endif
            if(pos<phase)continue;
            U x=pos-phase;
            if(window>1 && (x>=valid_starts[id] || word_at(id,x)!=full))continue;
            total+=origins_begin[id+1]-origins_begin[id];
        }
        return total;
    }
    void find(U full,U strand,vector<Hit>& out)const{
        auto [anchor,phase]=minimizer(full);
        if(layout==2 && binary_search(heavy.begin(),heavy.end(),anchor)){
            if(!group_keys.empty()){
                auto it=lower_bound(group_keys.begin(),group_keys.end(),full);
                if(it==group_keys.end() || *it!=full)return;
                size_t g=size_t(it-group_keys.begin());
                for(U i=group_starts[g];i<group_starts[g+1];++i){
                    U address=group_addresses[i];project(address>>10,address&1023,strand,out);
                }
                return;
            }
            for(auto i=lower_bound(direct.begin(),direct.end(),V(full)<<32);
                i!=direct.end() && U(*i>>32)==full;++i){
                U address=U(*i);project(address>>10,address&1023,strand,out);
            }
        }else lookup(anchor,full,phase,strand,out);
    }
    void lookup(U anchor,U full,U phase,U strand,vector<Hit>& out)const{
        U bucket=anchor>>lows.width;
        U desired=anchor&((U(1)<<lows.width)-1);
        U lo=offsets[bucket],end=offsets[bucket+1],hi=end;
        while(lo<hi){U mid=lo+(hi-lo)/2;if(lows.at(mid)<desired)lo=mid+1;else hi=mid;}
        while(lo<end && lows.at(lo)==desired){
            #if ADDRESSES
            U addr=native_addresses[lo++],id=addr>>10,pos=addr&1023;
#else
            U addr=addresses.at(lo++),id=addr>>light_pos_bits,pos=addr&((U(1)<<light_pos_bits)-1);
#endif
            if(pos<phase)continue;
            U x=pos-phase;
            if(window>1 && (x>=valid_starts[id] || word_at(id,x)!=full))continue;
            project(id,x,strand,out);
        }
    }

 vector<U> native_addresses;
 int64_t delta_bytes=0;
 U light_pos_bits=10;
 bool packed_directory=false;
 static V packed_vector_bytes(V n,U width){return 12+8*((n*width+63)/64+1);}
 PackedWords counts_for_disk() const {
    U largest=0;
    for(size_t i=1;i<offsets.size();++i)largest=max(largest,offsets[i]-offsets[i-1]);
    PackedWords lengths;lengths.allocate(offsets.size()-1,bits(largest));
    for(size_t i=1;i<offsets.size();++i)lengths.set(i-1,offsets[i]-offsets[i-1]);
    return lengths;
 }
 PackedWords lows,addresses;vector<U> offsets;
 vector<Tile> tiles;vector<V> post;
 void build(const vector<string>& ref){
  if(rule==1){
    slot_prefix.push_back(0);for(auto& seq:ref){
      V end=V(slot_prefix.back())+(seq.size()+stride-1)/stride;
      if(end>UINT32_MAX)throw runtime_error("regular slot overflow");
      slot_prefix.push_back(U(end));
    }
  }
  if(rule==3){
    if((seed_length&1u)==0)throw runtime_error("CLMT requires odd seed_length");
    U half=(seed_length-1)/2;
    unordered_map<string,U> cids;
    for(U h=0;h<ref.size();++h){
      auto& s=ref[h];
      if(s.size()<seed_length)continue;
      auto cuts=clmt_cuts(s);
      for(size_t i=0;i+1<cuts.size();++i){
        U ca=cuts[i], cb=cuts[i+1], n=cb-ca, ext_start=ca-half, ext_len=n+seed_length-1;
        string sub=s.substr(ext_start,ext_len);
        string rsub=rc(sub);
        U is_rc=(rsub<sub)?1u:0u;
        string key=is_rc?move(rsub):move(sub);
        auto [it,added]=cids.try_emplace(key,U(tiles.size()));
        if(added)tiles.push_back({it->first,n,{}});
        if(ext_start>=(1u<<31))throw runtime_error("ext_start overflow");
        tiles[it->second].occ.push_back({h,(ext_start<<1)|is_rc});
      }
    }
    cids.clear();make_postings();encode_origins();
    return;
  }
  map<pair<U,string>,U> ids;
  for(U h=0;h<ref.size();h++){auto& s=ref[h];U start=0,k=0,part=0;
   for(U end=1;end<=s.size();end++){
    k=((k<<2)|base4(s[end-1]))&0x3fffffff;U n=end-start;
    bool cut=rule==0?(end==s.size()||n==maximum||(n>=minimum&&mix(k)%modulus==0)):
      (end==s.size()||n==U(stride));
    if(!cut)continue;
    ++part;
    string ctx=s.substr(start,n+seed_length-1);
    auto [it,added]=ids.try_emplace({n,ctx},tiles.size());
    if(added)tiles.push_back({move(ctx),n,{}});
    tiles[it->second].occ.push_back({h,start});start=end;
   }
  }
  ids.clear();make_postings();encode_origins();
 }
 void save(const string& path){
   ofstream f(path,ios::binary);f.exceptions(ios::badbit|ios::failbit);
   bool compact_light=light_pos_bits!=10 || packed_directory;
   U magic=group_keys.empty()?0x54494c33:0x54494c34;
   put(f,magic+(compact_light?2:0));put(f,layout);put(f,window);
   dump(f,bases_begin);dump(f,origins_begin);dump(f,valid_starts);dump(f,dna);put(f,seed_length);put(f,rule);
   if(rule==1){put(f,stride);dump(f,slot_prefix);}else run_ids.save(f);positions.save(f);
   dump(f,heavy);
   if(group_keys.empty())dump(f,direct);
   else{dump(f,group_keys);dump(f,group_starts);dump(f,group_addresses);}
   if(compact_light)put(f,uint8_t(light_pos_bits|(packed_directory?16:0)));
   if(packed_directory){
       // Bucket count is implicit in the suffix width saved first.
       lows.save(f);counts_for_disk().save(f);
   }else{dump(f,offsets);lows.save(f);}
   addresses.save(f);
 }
 void load(const string& path){
   ifstream f(path,ios::binary);f.exceptions(ios::badbit|ios::failbit);U magic;get(f,magic);
   bool compact_light=(magic==0x54494c35 || magic==0x54494c36);
   if(compact_light)magic-=2;
   get(f,layout);get(f,window);
   if((magic!=0x54494c33 && magic!=0x54494c34) || layout>2 || window<1 || window>8)throw runtime_error("invalid tile format");
   take(f,bases_begin);take(f,origins_begin);take(f,valid_starts);take(f,dna);get(f,seed_length);get(f,rule);
   if(rule==1){get(f,stride);take(f,slot_prefix);make_pages();}else if(rule==0 || rule==3)run_ids.load(f);else throw runtime_error("origin codec");
   positions.load(f);
   take(f,heavy);
   group_keys.clear();group_starts.clear();group_addresses.clear();direct.clear();
   if(magic==0x54494c33)take(f,direct);
   else{
       take(f,group_keys);take(f,group_starts);take(f,group_addresses);
       if(group_keys.empty() || group_starts.size()!=group_keys.size()+1 || group_starts.front()!=0 ||
          group_starts.back()!=group_addresses.size() || !is_sorted(group_starts.begin(),group_starts.end()))
           throw runtime_error("invalid grouped posting ranges");
   }
   light_pos_bits=10;packed_directory=false;
   if(compact_light){
      uint8_t metadata;get(f,metadata);light_pos_bits=metadata&15;packed_directory=metadata&16;
      if(light_pos_bits>10 || metadata>26)throw runtime_error("invalid light metadata");
   }
   if(packed_directory){
       lows.load(f);PackedWords lengths;lengths.load(f);
       U keybits=2*(seed_length+1-window);
       if(keybits>=32 || lows.width>keybits || lengths.width>32)throw runtime_error("bad directory width");
       size_t buckets=size_t(1)<<(keybits-lows.width);
       if(lengths.words.size()!=(V(buckets)*lengths.width+63)/64+1)throw runtime_error("bad directory length");
       offsets.assign(buckets+1,0);
       for(size_t i=0;i<buckets;++i){
          V end=V(offsets[i])+lengths.at(i);if(end>UINT32_MAX)throw runtime_error("directory overflow");
          offsets[i+1]=U(end);
       }
   }else{take(f,offsets);lows.load(f);}
   addresses.load(f);
   delta_bytes=0;
#if ADDRESSES
   native_addresses.resize(offsets.back());
   for(size_t i=0;i<native_addresses.size();++i){
       U address=addresses.at(i);
       native_addresses[i]=((address>>light_pos_bits)<<10)|(address&((1u<<light_pos_bits)-1));
   }
   delta_bytes+=int64_t(native_addresses.capacity())*4-int64_t(addresses.words.capacity())*8;
   vector<V>().swap(addresses.words);
#endif
#if ORIGINS
   origins.resize(origins_begin.back());
   for(size_t j=0;j<origins.size();++j)origins[j]=origin_at(U(j));
   delta_bytes+=int64_t(origins.capacity())*8-int64_t(run_ids.words.capacity()+positions.words.capacity())*8
                -int64_t(slot_prefix.capacity()+slot_pages.capacity())*4;
   vector<V>().swap(positions.words);vector<V>().swap(run_ids.words);
   vector<U>().swap(slot_prefix);vector<U>().swap(slot_pages);
#endif
 }
 void compress(){
  if(post.size()>UINT32_MAX)throw runtime_error("posting count exceeds directory representation");
  U prefix=0;
  const U keybits=2*(seed_length+1-window);
  while(prefix<keybits && (V(16)<<prefix)<post.size())++prefix;
  U buckets=U(1)<<prefix, low=keybits-prefix;
  U maxaddr=0;
  for(V p:post)maxaddr=max(maxaddr,U(p));
  U bits=0;while((V(1)<<bits)<=maxaddr)++bits;
  lows.allocate(post.size(),low);addresses.allocate(post.size(),bits);
  offsets.assign(size_t(buckets)+1,0);
  for(size_t i=0;i<post.size();++i){
   U key=post[i]>>32;
   ++offsets[(key>>low)+1];
   lows.set(i,key&((U(1)<<low)-1));addresses.set(i,U(post[i]));
  }
  for(size_t i=1;i<offsets.size();i++)offsets[i]+=offsets[i-1];
  U largest_pos=0;
  for(V entry:post)largest_pos=max(largest_pos,U(entry)&1023);
  U posbits=Index::bits(largest_pos);
  U max_compact=0;
  for(V entry:post){
    U addr=U(entry);max_compact=max(max_compact,((addr>>10)<<posbits)|(addr&1023));
  }
  U width=Index::bits(max_compact);
  if(packed_vector_bytes(post.size(),width)+1<packed_vector_bytes(post.size(),addresses.width)){
    PackedWords compact;compact.allocate(post.size(),width);
    for(size_t i=0;i<post.size();++i){
       U addr=U(post[i]);compact.set(i,((addr>>10)<<posbits)|(addr&1023));
    }
    addresses=move(compact);light_pos_bits=posbits;
  }
  auto lengths=counts_for_disk();
  packed_directory=packed_vector_bytes(offsets.size()-1,lengths.width)+1<8+4*offsets.size();
  vector<V>().swap(post);
 }

};
vector<string> lines(string f,bool fa=false){
 ifstream in(f);if(!in)throw runtime_error(f);
 vector<string> out;string l,cur;bool in_rec=false;
 while(getline(in,l)){
  if(!l.empty()&&l.back()=='\r')l.pop_back();
  if(l.empty())continue;
  if(fa){
   if(l[0]=='>'){if(in_rec){out.push_back(move(cur));cur.clear();}in_rec=true;}
   else cur+=l;
  }else out.push_back(move(l));
 }
 if(fa&&in_rec)out.push_back(move(cur));
 return out;
}
void order_hits(vector<Hit>& hits) {
 if(hits.size()<512){sort(hits.begin(),hits.end());return;}
 // Input strand order is stable. Sort remaining tuple fields least significant first.
 vector<Hit> scratch(hits.size());
 for(int field:{2,1,0}){
  U varying=0,first=hits.front()[field];
  for(const Hit& h:hits)varying|=h[field]^first;
  for(unsigned shift=0;shift<32;shift+=10){
   if(!((varying>>shift)&1023))continue;
   array<size_t,1024> offset{};
   for(const Hit& h:hits)++offset[(h[field]>>shift)&1023];
   size_t total=0;
   for(size_t& count:offset){size_t next=total+count;count=total;total=next;}
   for(const Hit& h:hits)scratch[offset[(h[field]>>shift)&1023]++]=h;
   hits.swap(scratch);
  }
 }
}

