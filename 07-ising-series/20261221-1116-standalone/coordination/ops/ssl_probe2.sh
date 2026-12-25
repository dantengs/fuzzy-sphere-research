set -eu
printf '%s\n' setup > phase
source "$R/staging/cc_standalone2.sh"
printf '%s\n' link > phase
rpm -q openssl-libs
cat > probe.cpp <<'CPP'
#include <openssl/sha.h>
#include <array>
#include <cstdint>
int main() {
    std::array<unsigned char,SHA256_DIGEST_LENGTH> digest{};
    return SHA256(reinterpret_cast<const unsigned char *>("abc"),3,digest.data()) != nullptr && digest[0]==0xba ? 0 : 1;
}
CPP
g++ -std=c++17 -O3 probe.cpp -lcrypto -o probe
readelf -d probe | grep NEEDED
./probe
printf '%s\n' openssl_compatible > phase
