// Purpose: Stream FASTQ and reproduce author mode-2 adapter trimming and collapse
// Created: 2026-10-30
// Creator: Quasimodo
// Last modified: 2026-10-30
#include <zlib.h>
#include <cstdint>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
int main(int argc,char**argv){try{
 if(argc!=4)throw std::runtime_error("usage: collapse-fastq input.gz output.fa qc.tsv");
 gzFile f=gzopen(argv[1],"rb");if(!f)throw std::runtime_error("cannot open input");gzbuffer(f,1<<20);
 char b[8192];std::string h,s,p,q,trim,ad="TGGAATTCTCGGGTGCCAAGG";
 std::unordered_map<std::string,uint64_t> counts;uint64_t n=0,clipped=0,retained=0;std::map<size_t,uint64_t> lens;
 auto line=[&](std::string &v){if(!gzgets(f,b,sizeof b))return false;v=b;while(!v.empty()&&(v.back()=='\n'||v.back()=='\r'))v.pop_back();return true;};
 while(line(h)){if(!line(s)||!line(p)||!line(q)||h.empty()||h[0]!='@'||p.empty()||p[0]!='+'||s.size()!=q.size())throw std::runtime_error("invalid FASTQ record");
 ++n;for(char &c:s){c=toupper(c);if(c=='U')c='T';if(c=='.')c='N';}
 size_t pos=s.find(ad.substr(0,15),1);if(pos==std::string::npos){for(int k=14;k>=5;--k){auto j=s.rfind(ad.substr(0,k));if(j!=std::string::npos&&j>=18){pos=j;break;}}}
 trim=pos==std::string::npos?s:s.substr(0,pos);clipped+=(trim.size()!=s.size());lens[trim.size()]++;
 if(trim.size()>=16){counts[trim]++;retained++;}
 }
 int err;gzerror(f,&err);if(err!=Z_OK&&err!=Z_STREAM_END)throw std::runtime_error("gzip read error");gzclose(f);
 std::vector<std::pair<std::string,uint64_t>> v(counts.begin(),counts.end());std::sort(v.begin(),v.end(),[](auto&a,auto&b){return a.second!=b.second?a.second>b.second:a.first<b.first;});
 std::ofstream out(argv[2]);uint64_t running=0;for(auto &x:v){out<<">mmu_"<<running<<"_x"<<x.second<<'\n'<<x.first<<'\n';running+=x.second;}
 std::ofstream qc(argv[3]);qc<<"metric\tvalue\nraw_reads\t"<<n<<"\nadapter_trimmed_reads\t"<<clipped<<"\nretained_reads\t"<<retained<<"\nunique_retained\t"<<v.size()<<'\n';for(auto&x:lens)qc<<"length_"<<x.first<<'\t'<<x.second<<'\n';
 std::cerr<<argv[1]<<" raw="<<n<<" retained="<<retained<<" unique="<<v.size()<<'\n';
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}return 0;}
