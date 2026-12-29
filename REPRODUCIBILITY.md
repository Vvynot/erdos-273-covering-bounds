# Reproducibility Guide

```bash
git clone https://github.com/Vvynot/erdos-273-covering-bounds.git
cd erdos-273-covering-bounds/scripts
g++ -O2 -frounding-math -Wall -Wextra -std=c++17 verify_cert.cpp -o verify_cert
python3 verify.py
cd ..
sha256sum -c SHA256SUMS
```
