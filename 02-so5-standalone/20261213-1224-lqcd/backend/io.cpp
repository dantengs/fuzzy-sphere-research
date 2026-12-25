#include "io.hpp"
#include <openssl/evp.h>
#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <set>
#include <memory>

namespace dqcp {
namespace {
constexpr char magic[]="DQCP1";
std::string hex(const unsigned char* bytes) {
    std::ostringstream s;
    for(int i=0;i<32;++i) s<<std::hex<<std::setw(2)<<std::setfill('0')<<int(bytes[i]);
    return s.str();
}
std::string hash_text(const std::string& s) {
    unsigned char md[EVP_MAX_MD_SIZE];
    check(EVP_Digest(s.data(),s.size(),md,nullptr,EVP_sha256(),nullptr)==1,"SHA-256 failed");
    return hex(md);
}
void sync_path(const fs::path& p) {
    int fd=::open(p.c_str(),O_RDONLY);
    check(fd>=0,"open for sync failed");
    int rc=::fsync(fd); ::close(fd);
    check(rc==0,"fsync failed");
}
void save(const fs::path& p,const std::string& value) {
    std::ofstream out(p); out.exceptions(std::ios::failbit|std::ios::badbit);
    out<<value; out.close(); sync_path(p);
}
std::string contents(const fs::path& p) {
    std::ifstream in(p);
    check(bool(in),"cannot open "+p.string());
    return {std::istreambuf_iterator<char>(in),{}};
}
size_t itemsize(const std::string& tag) {
    if(tag=="u1")return 1;
    if(tag=="f8"||tag=="u8")return 8;
    if(tag=="c16")return 16;
    if(tag=="i4")return 4;
    throw std::runtime_error("unknown numeric type "+tag);
}
void validate(const Array& a) {
    const auto size=itemsize(a.type);
    check(!a.shape.empty() && a.shape.size()<=8 && a.data.size()%size==0 &&
          a.data.size()/size==elements(a.shape),"invalid array length");
    if(a.type=="c16" || a.type=="f8") {
        for(size_t j=0;j<a.data.size();j+=8) {
            double x; std::memcpy(&x,a.data.data()+j,8);
            if(!std::isfinite(x)) throw std::runtime_error("nonfinite input or checkpoint");
        }
    }
}
void write_arrays(const fs::path& path,const Inputs& data) {
    std::ofstream f(path,std::ios::binary);
    f.exceptions(std::ios::failbit|std::ios::badbit); f<<magic<<'\n';
    for(auto& [k,v]:data.arrays) {
        validate(v);
        check(elements(v.shape)<=(size_t(1)<<31),"oversized checkpoint array");
        f<<k<<' '<<v.type<<' '<<v.shape.size();
        for(auto d:v.shape) f<<' '<<d;
        f<<'\n'; f.write(v.data.data(),v.data.size());
    }
    f<<"END\n"; f.close(); sync_path(path);
}
bool token(const std::string& s) {
    return !s.empty() && s.size()<128 && s.find_first_not_of(
        "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")==std::string::npos;
}
} // namespace

std::vector<uint8_t> field_digest(const std::vector<double>& fields) {
    std::vector<uint8_t> md(32);
    check(EVP_Digest(fields.data(),fields.size()*sizeof(double),md.data(),nullptr,
                     EVP_sha256(),nullptr)==1,"field SHA-256 failed");
    return md;
}

std::string hash_file(const fs::path& file) {
    std::ifstream f(file,std::ios::binary); check(bool(f),"cannot read "+file.string());
    std::unique_ptr<EVP_MD_CTX,decltype(&EVP_MD_CTX_free)> ctx(EVP_MD_CTX_new(),EVP_MD_CTX_free);
    check(ctx && EVP_DigestInit_ex(ctx.get(),EVP_sha256(),nullptr)==1,"hash init failed");
    char buf[65536];
    while(f) {
        f.read(buf,sizeof buf);
        check(EVP_DigestUpdate(ctx.get(),buf,f.gcount())==1,"hash read failed");
    }
    unsigned char md[EVP_MAX_MD_SIZE];
    check(f.eof() && EVP_DigestFinal_ex(ctx.get(),md,nullptr)==1,"hash finalization failed");
    return hex(md);
}

Inputs read_arrays(const fs::path& path) {
    static_assert(sizeof(double)==8 && sizeof(Z)==16 && sizeof(int)==4);
    uint16_t endian=1;
    check(*reinterpret_cast<unsigned char*>(&endian)==1,"only little endian supported");
    std::ifstream f(path,std::ios::binary);
    std::string line;
    check(std::getline(f,line) && line==magic,"unknown record version");
    Inputs data;
    const auto bytes=fs::file_size(path);
    while(std::getline(f,line) && line!="END") {
        std::istringstream is(line);
        std::string k; size_t rank=0; Array a;
        check((is>>k>>a.type>>rank) && token(k) && rank>=1 && rank<=8,"bad descriptor");
        a.shape.resize(rank);
        for(auto& d:a.shape) check(bool(is>>d) && d>0,"bad extent");
        check(is.eof(),"trailing shape values");
        auto count=elements(a.shape), width=itemsize(a.type);
        check(count<=(size_t(1)<<31) && count<=bytes/width,"oversize record");
        a.data.resize(count*width);
        check(bool(f.read(a.data.data(),a.data.size())),"truncated record");
        validate(a);
        check(data.arrays.emplace(k,std::move(a)).second,"duplicate array "+k);
    }
    check(line=="END" && f.peek()==EOF,"partial or trailing data");
    return data;
}

std::string identifier(const Inputs& src,const std::string& key) {
    auto x=src.get<uint8_t>(key,{64});
    std::string value(x.begin(),x.end());
    check(value.find_first_not_of("0123456789abcdef")==std::string::npos,"invalid ID");
    return value;
}
Config configuration(const Inputs& in) {
    Config c{};
    // The extra field also makes this layout fail closed on the v2 reader.
    check(in.arrays.at("integers").shape==Shape{9},"missing implementation revision");
    auto i=in.get<int>("integers",{9});
    check(i[8]==implementation_revision,"incompatible implementation revision");
    auto x=in.get<double>("parameters",{10});
    c.n=i[0]; c.slices=i[1]; c.warmup=i[2]; c.block_length=i[3]; c.measure_every=i[4];
    c.checkpoint_every=i[5]; c.trace=i[6]; c.zeros=i[7];
    c.dt=x[0]; c.g=x[1]; c.step=x[2]; c.collective_step=x[3]; c.bridge_weight=x[4];
    c.bridge_theta0=x[5]; c.target=x[6]; c.max_condition=x[7]; c.max_residual=x[8]; c.dd_threshold=x[9];
    check(c.n>=2 && c.n<=8192 && c.slices>=2 && c.warmup>=0 && c.block_length>0 &&
          c.measure_every>0 && c.checkpoint_every>0 && c.trace>=0 && c.trace<=2 && (i[7]==0||i[7]==1) &&
          c.block_length<=(INT32_MAX-c.warmup-1)/3/c.measure_every &&
          c.dt>0 && c.g>=0 && c.g<=4 && c.step>0 && c.step<1 &&
          c.collective_step>=0 && c.collective_step<1 && c.bridge_weight>=0 && c.bridge_theta0>0 &&
          c.target>0 && c.target<1 && c.max_condition>1 && c.max_residual==1e-11 &&
          c.dd_threshold>=0,"invalid runtime parameters");
    c.width=2*c.n*(2*c.n-1)*(c.g==0?1:(c.g==4?3:4));
    const size_t p=in.arrays.at("pairs").shape.at(0);
    auto pairs=in.get<int>("pairs",{p,2});
    for(size_t j=0;j<p;++j)c.pairs.emplace_back(pairs[2*j],pairs[2*j+1]);
    c.relatives=in.get<int>("relatives",{in.arrays.at("relatives").shape.at(0)});
    return c;
}

Journal::Journal(const fs::path& root,const Inputs& parameters,const std::string& hash,
                 const fs::path& blas,const std::string& mode,const std::string& id)
    :dir(root/"checkpoints"),attempt(id),problem(identifier(parameters,"problem_id")),
     run(identifier(parameters,"run_id")),input(hash),binary(hash_file("/proc/self/exe")),library(hash_file(blas)) {
    check(token(attempt),"invalid attempt id");
    check(!fs::exists(root/"summary.json") && !fs::exists(root/"summary.npz") &&
          !fs::exists(root/"COMPLETE"),"analysis archive is read-only");
    binding=hash_text(input+binary+library+mode);
    mode_name=mode;
    fs::create_directories(dir);
    lock=::open((dir/"writer.lock").c_str(),O_RDWR|O_CREAT,0600);
    check(lock>=0 && flock(lock,LOCK_EX|LOCK_NB)==0,"run already has a writer");
}
Journal::~Journal(){ if(lock>=0)::close(lock); }

std::string Journal::manifest(int number,int sweep,int measurements,const std::string& sum) const {
    std::ostringstream os;
    os<<"{\"schema\":\"DQCP1\",\"generation\":"<<number<<",\"sweep\":"<<sweep
      <<",\"implementation\":\"cpp17-chain/"<<implementation_revision<<"\""
      <<",\"mode\":\""<<mode_name<<"\",\"measurements\":"<<measurements<<",\"attempt\":\""<<attempt
      <<"\",\"parent\":\""<<parent<<"\",\"binding\":\""<<binding
      <<"\",\"problem_id\":\""<<problem<<"\",\"run_id\":\""<<run
      <<"\",\"input_sha256\":\""<<input<<"\",\"binary_sha256\":\""<<binary
      <<"\",\"blas_sha256\":\""<<library<<"\",\"sha256\":\""<<sum<<"\"}\n";
    return os.str();
}

namespace {
// Store large append-only tensors once. A content hash in state.bin commits
// to both the segment and its predecessor. Scalar series stay in state.bin.
const std::set<std::string> traces={"layers","greens","singlet_one","singlet_two",
    "spin","spin_one","components","structure"};

void flush_trace(Inputs& state,const fs::path& dir,const fs::path& temp,int end) {
    Inputs segment;
    int rows=0;
    for(const auto& name:traces) {
        auto it=state.arrays.find(name);
        if(it==state.arrays.end()) continue;
        const auto n=it->second.shape.at(0);
        check(n>0 && n<=size_t(end) && (!rows || n==size_t(rows)),"inconsistent trace rows");
        rows=int(n);
        segment.arrays.insert(state.arrays.extract(it));
    }
    if(!rows)return;
    check(bool(state.arrays.count("_trace_head"))==(rows<end),"missing trace predecessor");
    if(rows<end)segment.arrays.insert(state.arrays.extract("_trace_head"));
    segment.put<int>("_range",{end-rows,end},{2});
    const auto path=temp/"segment.bin";
    write_arrays(path,segment);
    auto sum=hash_file(path);
    const auto store=dir/"segments";
    if(fs::create_directory(store))sync_path(dir);
    auto dst=store/(sum+".bin");
    if(fs::exists(dst) && hash_file(dst)==sum)fs::remove(path);
    else fs::rename(path,dst);
    sync_path(store);
    check(hash_file(dst)==sum,"segment checksum failed");
    state.put<uint8_t>("_trace_head",{sum.begin(),sum.end()},{64});
}

bool complete_trace(const Inputs& state,const fs::path& dir) {
    if(!state.arrays.count("_trace_head"))return true;
    int end=state.get<int>("_state",{4})[3];
    std::string head=identifier(state,"_trace_head");
    while(end>0) {
        const auto path=dir/"segments"/(head+".bin");
        if(!fs::is_regular_file(path) || hash_file(path)!=head)return false;
        auto segment=read_arrays(path);
        auto range=segment.get<int>("_range",{2});
        if(range[1]!=end || range[0]<0 || range[0]>=end)return false;
        end=range[0];
        if(!end)return !segment.arrays.count("_trace_head");
        head=identifier(segment,"_trace_head");
    }
    return false;
}
} // namespace

std::optional<Inputs> Journal::load() {
    std::vector<int> ids;
    for(auto& entry:fs::directory_iterator(dir)){
        auto s=entry.path().filename().string();
        if(entry.is_directory() && !s.empty() && s.find_first_not_of("0123456789")==std::string::npos)
            ids.push_back(std::stoi(s));
    }
    std::sort(ids.rbegin(),ids.rend());
    if(ids.empty())return {};
    generation=ids.front();
    for(int id:ids){
        auto p=dir/std::to_string(id);
        if(!fs::exists(p/"COMPLETE")||!fs::exists(p/"manifest.json")||!fs::exists(p/"state.bin"))continue;
        auto raw=contents(p/"manifest.json");
        if(hash_text(raw)!=contents(p/"COMPLETE"))continue;
        check(raw.find("\"implementation\":\"cpp17-chain/"+std::to_string(implementation_revision)+"\"")!=std::string::npos &&
              raw.find("\"binding\":\""+binding+"\"")!=std::string::npos &&
              raw.find("\"generation\":"+std::to_string(id)+",")!=std::string::npos,
              "incompatible checkpoint binding or generation");
        auto sum=hash_file(p/"state.bin");
        if(raw.find("\"sha256\":\""+sum+"\"")==std::string::npos)continue;
        auto data=read_arrays(p/"state.bin");
        if(!complete_trace(data,dir))continue;
        good.push_back(id);
        parent=hash_text(raw);
        // Repair an interrupted index update, including after the final sweep.
        auto index=dir/("latest-"+attempt);
        save(index,std::to_string(id)+"\n"); fs::rename(index,dir/"latest"); sync_path(dir);
        if(id!=generation)std::cerr<<"recovered previous valid generation "<<id<<'\n';
        return data;
    }
    throw std::runtime_error("no verified generation remains");
}

void Journal::failed_measurement(const Inputs& fixed,int sweep,const std::string& reason) const {
    // A failed field is diagnostic only. It has no checkpoint index or restart state.
    const auto root=dir.parent_path()/"failure_dumps";
    fs::create_directories(root);
    const auto dump=root/(attempt+"-"+std::to_string(sweep));
    check(fs::create_directory(dump),"failure dump already exists");
    write_arrays(dump/"fixed.bin",fixed);
    save(dump/"reason.txt",reason+"\n");
    save(dump/"input.sha256",input+"\n");
    save(dump/"sha256.txt",hash_file(dump/"fixed.bin")+"  fixed.bin\n"+
         hash_file(dump/"reason.txt")+"  reason.txt\n"+
         hash_file(dump/"input.sha256")+"  input.sha256\n");
    sync_path(dump);
}

void Journal::publish(Inputs& data,int sweep,int measurements) {
    int id=++generation;
    auto temp=dir/("pending-"+attempt+"-"+std::to_string(id));
    auto dst=dir/std::to_string(id);
    check(fs::create_directory(temp),"checkpoint staging exists");
    if(sweep>0)flush_trace(data,dir,temp,measurements);
    write_arrays(temp/"state.bin",data);
    auto sum=hash_file(temp/"state.bin");
    auto meta=manifest(id,sweep,measurements,sum);
    save(temp/"manifest.json",meta);
    check(contents(temp/"manifest.json")==meta && sum==hash_file(temp/"state.bin"),"write verification failed");
    save(temp/"COMPLETE",hash_text(meta)); sync_path(temp);
    fs::rename(temp,dst); sync_path(dir);
    auto index=dir/("latest-"+attempt);
    save(index,std::to_string(id)+"\n"); fs::rename(index,dir/"latest"); sync_path(dir);
    parent=hash_text(meta);
    good.push_back(id);
    if(good.size()>2) {
        auto old=dir/std::to_string(good.front()); good.erase(good.begin());
        for(auto name:{"COMPLETE","state.bin","manifest.json"})fs::remove(old/name);
        fs::remove(old);
    }
}
} // namespace dqcp
