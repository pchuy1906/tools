cat << 'EOF' > bonds.dat
4
0
1.0e-15
1
H  H  0.900
C  H  1.400
N  H  1.450
O  H  1.350
F  H  1.200
Cl H  1.650
C  C  1.900
C  N  1.800
C  O  1.800
C  F  1.750
C  Cl 2.250
N  N  1.750
N  O  1.650
N  F  1.750
N  Cl 2.200
O  O  1.700
O  F  1.800
O  Cl 2.150
F  F  1.800
F  Cl 2.100
Cl Cl 2.500
EOF

python ~/tools/others/molanal_large.py
