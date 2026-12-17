#include "index.inc"
int main(int argc,char**argv){
    if(argc<6||argc>8)return 2;
    auto seq=lines(argv[1],true);
    U cdc_min=(argc>=7)?U(stoul(argv[6])):32u;
    U cdc_mod=(argc>=8)?U(stoul(argv[7])):16u;
    for(int width=stoi(argv[2]);width<=stoi(argv[3]);++width){
        Index x;
        if(width<=-1000){x.rule=3;x.clmt_r=U(-width-1000);x.clmt_s=16;x.sync_closed=true;x.maximum=256;}
        else if(width<0){x.rule=3;x.clmt_r=U(-width);x.clmt_s=16;x.maximum=256;}
        else{x.rule=(width!=0);x.stride=width;x.minimum=cdc_min;x.modulus=cdc_mod;x.maximum=256;}
        x.window=4;x.layout=2;
        x.build(seq);x.compress();x.group_direct();
        x.save(argv[4]);
        ofstream out(argv[4],ios::binary|ios::app);
        put(out,x.seed_length);
        vector<array<U,2>> origin;
        for(U i=0;i<seq.size();++i)origin.push_back({i,0});
        dump(out,origin);out.close();
        V direct=8+8*x.direct.size();
        if(!x.group_keys.empty())direct=24+4*(x.group_keys.size()+x.group_starts.size()+x.group_addresses.size());
        V heavy=8+4*x.heavy.size();
        V light=24+8*(x.lows.words.size()+x.addresses.words.size());
        light+=x.packed_directory?12+8*x.counts_for_disk().words.size():8+4*x.offsets.size();
        light+=x.packed_directory||x.light_pos_bits!=10;
        auto bytes=filesystem::file_size(argv[4]);
        cout<<argv[5]<<","<<width<<","<<x.valid_starts.size()<<","<<x.heavy.size()<<","<<direct+heavy<<","<<light<<","<<bytes-direct-heavy-light<<","<<bytes<<"\n";
    }
}
