#!/usr/bin/env python3
"""Differential functional test for the repository's ML-KEM-768 implementation.

Requires a C++17 compiler and: python -m pip install kyber-py
This is not a constant-time test or a FIPS validation.
"""
import argparse
import hashlib
import os
import random
import shutil
import subprocess
import sys
import tempfile

DRIVER = r"""
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#define private public
#include <Tools/MLKEM/q_ml_kem.hpp>
#undef private
using namespace QU4SAR;
static std::vector<uint8_t> unhex(const std::string& h) {
    if (h.size() & 1U) throw std::runtime_error("odd hex length");
    std::vector<uint8_t> v;
    for (size_t i=0;i<h.size();i+=2)
        v.push_back(static_cast<uint8_t>(std::stoul(h.substr(i,2),nullptr,16)));
    return v;
}
static std::string hex(const std::vector<uint8_t>& v) {
    static const char* d="0123456789abcdef"; std::string s;
    for (uint8_t b:v) { s+=d[b>>4]; s+=d[b&15]; } return s;
}
int main() {
    std::string cmd,a,b; size_t n=0;
    while (std::cin>>cmd) try {
        if(cmd=="KG") { std::cin>>a; auto r=QMLKEM::keygen(unhex(a)); std::cout<<hex(r.first)<<" "<<hex(r.second)<<"\n"; }
        else if(cmd=="EN") { std::cin>>a>>b; auto r=QMLKEM::encapsulate(unhex(a),unhex(b)); std::cout<<hex(r.first)<<" "<<hex(r.second)<<"\n"; }
        else if(cmd=="DE") { std::cin>>a>>b; std::cout<<hex(QMLKEM::decapsulate(unhex(a),unhex(b)))<<"\n"; }
        else if(cmd=="SHA3_256") { std::cin>>a; std::cout<<hex(QMLKEM::sha3_256(unhex(a)))<<"\n"; }
        else if(cmd=="SHA3_512") { std::cin>>a; std::cout<<hex(QMLKEM::sha3_512(unhex(a)))<<"\n"; }
        else if(cmd=="SHAKE128") { std::cin>>a>>n; std::cout<<hex(QMLKEM::shake128(unhex(a),n))<<"\n"; }
        else if(cmd=="SHAKE256") { std::cin>>a>>n; std::cout<<hex(QMLKEM::shake256(unhex(a),n))<<"\n"; }
        else std::cout<<"ERR unknown\n";
    } catch(const std::exception& e) { std::cout<<"EXC "<<e.what()<<"\n"; }
    std::cout.flush();
}
"""

def find_compiler():
    return next((shutil.which(x) for x in ("g++","clang++","c++") if shutil.which(x)),None)

class Driver:
    def __init__(self, path):
        self.p=subprocess.Popen([path],stdin=subprocess.PIPE,stdout=subprocess.PIPE,
                                 stderr=subprocess.PIPE,text=True,bufsize=1)
    def call(self,line):
        self.p.stdin.write(line+"\n"); self.p.stdin.flush()
        out=self.p.stdout.readline()
        if not out:
            raise RuntimeError("C++ driver exited early: "+self.p.stderr.read()[-3000:])
        return out.strip()
    def close(self):
        self.p.stdin.close(); code=self.p.wait(timeout=20)
        if code: raise RuntimeError("driver exit %d: %s"%(code,self.p.stderr.read()[-3000:]))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--include-dir",required=True)
    ap.add_argument("--source-file",required=True)
    ap.add_argument("--n",type=int,default=300)
    ap.add_argument("--seed",type=int,default=20261211)
    args=ap.parse_args()
    inc=os.path.abspath(args.include_dir); src=os.path.abspath(args.source_file)
    if not os.path.isfile(os.path.join(inc,"Tools/MLKEM/q_ml_kem.hpp")) or not os.path.isfile(src):
        print("error: ML-KEM source/header path invalid",file=sys.stderr); return 2
    if args.n<1: print("error: --n must be >= 1",file=sys.stderr); return 2
    try:
        from kyber_py.ml_kem import ML_KEM_768 as Ref
    except ImportError:
        print("error: pip install kyber-py",file=sys.stderr); return 2
    cc=find_compiler()
    if not cc: print("error: no C++ compiler",file=sys.stderr); return 2
    rnd=random.Random(args.seed)
    rb=lambda n: bytes(rnd.getrandbits(8) for _ in range(n))
    checks={}
    def chk(name,ok):
        good,total=checks.get(name,(0,0)); checks[name]=(good+int(bool(ok)),total+1)
    try:
        with tempfile.TemporaryDirectory(prefix="mlkem-diff-") as td:
            driver_cpp=os.path.join(td,"driver.cpp"); exe=os.path.join(td,"driver")
            open(driver_cpp,"w").write(DRIVER)
            build=subprocess.run([cc,"-std=c++17","-O2","-I",inc,driver_cpp,src,"-o",exe],
                                 capture_output=True,text=True)
            if build.returncode: raise RuntimeError("build failed:\n"+build.stderr)
            d=Driver(exe)
            try:
                for length in range(1,400):
                    msg=rb(length); hx=msg.hex()
                    chk("SHA3-256",d.call("SHA3_256 "+hx)==hashlib.sha3_256(msg).hexdigest())
                    chk("SHA3-512",d.call("SHA3_512 "+hx)==hashlib.sha3_512(msg).hexdigest())
                    chk("SHAKE128",d.call("SHAKE128 %s 672"%hx)==hashlib.shake_128(msg).hexdigest(672))
                    chk("SHAKE256-32",d.call("SHAKE256 %s 32"%hx)==hashlib.shake_256(msg).hexdigest(32))
                    chk("SHAKE256-128",d.call("SHAKE256 %s 128"%hx)==hashlib.shake_256(msg).hexdigest(128))
                for _ in range(args.n):
                    coins=rb(64); ek,dk=Ref.key_derive(coins)
                    got=d.call("KG "+coins.hex()).split()
                    chk("KeyGen ek",len(got)==2 and bytes.fromhex(got[0])==ek)
                    chk("KeyGen dk",len(got)==2 and bytes.fromhex(got[1])==dk)
                    m=rb(32); k_ref,ct_ref=Ref._encaps_internal(ek,m)
                    got=d.call("EN %s %s"%(ek.hex(),m.hex())).split()
                    chk("Encaps ct",len(got)==2 and bytes.fromhex(got[0])==ct_ref)
                    chk("Encaps ss",len(got)==2 and bytes.fromhex(got[1])==k_ref)
                    chk("Decaps valid",bytes.fromhex(d.call("DE %s %s"%(dk.hex(),ct_ref.hex())))==Ref.decaps(dk,ct_ref)==k_ref)
                    bad=bytearray(ct_ref); bad[rnd.randrange(len(bad))]^=1<<rnd.randrange(8); bad=bytes(bad)
                    got_ss=bytes.fromhex(d.call("DE %s %s"%(dk.hex(),bad.hex())))
                    chk("Implicit rejection",got_ss==Ref.decaps(dk,bad))
                ek,dk=Ref.key_derive(rb(64)); bad_ek=bytearray(ek)
                bad_ek[0]=1; bad_ek[1]=(bad_ek[1]&0xF0)|0x0D
                chk("Reject non-canonical ek",d.call("EN %s %s"%(bytes(bad_ek).hex(),rb(32).hex())).startswith("EXC"))
                bad_dk=bytearray(dk); bad_dk[1152+5]^=1
                _,ct=Ref._encaps_internal(ek,rb(32))
                chk("Reject dk with bad H(ek)",d.call("DE %s %s"%(bytes(bad_dk).hex(),ct.hex())).startswith("EXC"))
            finally: d.close()
    except Exception as e:
        print("error:",e,file=sys.stderr); return 2
    failed=False
    print("ML-KEM-768 differential test seed=%d, trials=%d"%(args.seed,args.n))
    for name,(good,total) in checks.items():
        ok=good==total; failed|=not ok
        print("  %-28s %4d/%-4d %s"%(name,good,total,"PASS" if ok else "FAIL"))
    print("RESULT:", "ALL CHECKS PASSED" if not failed else "MISMATCHES FOUND")
    return 1 if failed else 0
if __name__=="__main__": sys.exit(main())
