#!/usr/bin/env python3
"""
generate_summed_cross_sections.py

Computes H2O-H2O cross sections summed over the final states of the quencher
(incorporating Billing factor correction) from DB tables in:
  Cross_sections/U_*/cross_section_DB_U_*.txt
using channel lists from:
  Supporting_Files/para_channels.dat
  Supporting_Files/ortho_channels.dat
  (or ./para_channels.dat and ./ortho_channels.dat in the current directory)

Physical & Computational Definitions:
1. This script sums the cross sections over all final states of the quencher H2O
   and applies Billing's semiclassical energy correction factor:
     Billing Factor = [U + dE/2 + (dE^2)/(16*U)] / U
2. Output files (./MQCT_data_1 .. ./MQCT_data_6) store these quencher-final-state
   summed cross sections for each target transition and initial quencher state.
3. Downstream in Fortran (subroutine generate_TACS in engines.f90), these summed
   cross sections are Boltzmann-averaged over the initial states of the quencher
   to compute the true Thermally Averaged Cross-Sections (TACS) and rates.
"""

import os
import sys
import time

def load_channels(path, n=38):
    st = {}
    with open(path, 'r') as f:
        for _ in range(n):
            parts = f.readline().split()
            idx = int(parts[0])
            j, ka, kc = map(int, parts[1:4])
            e = float(parts[5])
            st[idx] = (j, ka, kc, e)
    return st

def main():
    start_time = time.time()
    print("===================================================================")
    print("     SUMMED CROSS-SECTION COMPUTATION (BILLING FACTOR)             ")
    print("===================================================================")

    base_dir = os.path.dirname(os.path.abspath(__file__))
    supp_dir = os.path.join(base_dir, 'Supporting_Files')

    # Locate channel definition files (check Supporting_Files/ first, then current folder)
    para_chan_file = os.path.join(supp_dir, 'para_channels.dat')
    ortho_chan_file = os.path.join(supp_dir, 'ortho_channels.dat')

    if not os.path.exists(para_chan_file):
        para_chan_file = os.path.join(base_dir, 'para_channels.dat')
    if not os.path.exists(ortho_chan_file):
        ortho_chan_file = os.path.join(base_dir, 'ortho_channels.dat')

    if not os.path.exists(para_chan_file) or not os.path.exists(ortho_chan_file):
        print("[ERROR] Channel definition files missing. Could not find para_channels.dat and ortho_channels.dat")
        sys.exit(1)

    p_chan = load_channels(para_chan_file, 38)
    o_chan = load_channels(ortho_chan_file, 38)

    db_dir = os.path.join(base_dir, 'Cross_sections')
    out_dir = base_dir  # Save MQCT_data_1..6 directly so repo code can take from here
    os.makedirs(out_dir, exist_ok=True)

    # Corrected folder and U values mapping
    u_mapping = [
        (1, 'U_133', 133.33),
        (2, 'U_200', 200.00),
        (3, 'U_266', 266.67),
        (4, 'U_400', 400.00),
        (5, 'U_533', 533.33),
        (6, 'U_707', 707.96),
    ]

    import zipfile
    import io

    for file_idx, folder_name, u_billing in u_mapping:
        db_file = os.path.join(db_dir, folder_name, f'cross_section_DB_{folder_name}.txt')
        db_zip_file = os.path.join(db_dir, folder_name, f'cross_section_DB_{folder_name}.txt.zip')
        out_file = os.path.join(out_dir, f'MQCT_data_{file_idx}')

        if os.path.exists(db_zip_file):
            target_file = db_zip_file
            is_zip = True
        elif os.path.exists(db_file):
            target_file = db_file
            is_zip = False
        else:
            print(f"  [ERROR] DB file not found: {db_file} (or .zip)")
            continue

        sum_map = {}
        t0 = time.time()
        
        if is_zip:
            z = zipfile.ZipFile(target_file, 'r')
            inner_name = f'cross_section_DB_{folder_name}.txt'
            f_bin = z.open(inner_name, 'r')
            f = io.TextIOWrapper(f_bin, encoding='utf-8')
        else:
            f = open(target_file, 'r')
            
        try:
            header = f.readline()
            for line in f:
                parts = line.split()
                if len(parts) < 19:
                    continue
                s1_j1, s1_ka1, s1_kc1, s1_j2, s1_ka2, s1_kc2 = map(int, parts[0:6])
                s2_j1, s2_ka1, s2_kc1, s2_j2, s2_ka2, s2_kc2 = map(int, parts[6:12])
                e1, e2 = float(parts[12]), float(parts[13])
                sig_qu, sig_ex = float(parts[16]), float(parts[18])

                s1_t, s2_t = (s1_j1, s1_ka1, s1_kc1), (s2_j1, s2_ka1, s2_kc1)
                s1_q, s2_q = (s1_j2, s1_ka2, s1_kc2), (s2_j2, s2_ka2, s2_kc2)

                dE_qu = e1 - e2
                bil_qu = (u_billing + dE_qu/2.0 + (dE_qu**2)/(16.0*u_billing)) / u_billing
                k_qu = (s2_t, s1_t, s2_q)
                sum_map[k_qu] = sum_map.get(k_qu, 0.0) + sig_qu * bil_qu

                dE_ex = e2 - e1
                bil_ex = (u_billing + dE_ex/2.0 + (dE_ex**2)/(16.0*u_billing)) / u_billing
                k_ex = (s1_t, s2_t, s1_q)
                sum_map[k_ex] = sum_map.get(k_ex, 0.0) + sig_ex * bil_ex
        finally:
            f.close()
            if is_zip:
                z.close()

        with open(out_file, 'w') as out:
            for i in range(1, 23):
                st_i = p_chan[i][:3]
                for k in range(1, 23):
                    st_k = p_chan[k][:3]
                    out.write(f'Target-H2O initial & final j, ka, kc {st_i[0]} {st_i[1]} {st_i[2]} {st_k[0]} {st_k[1]} {st_k[2]}\n')
                    out.write('Summed Cross-Sections for 38 para and 38 ortho Quencher-H2O\n')
                    for j in range(1, 39):
                        val = sum_map.get((st_i, st_k, p_chan[j][:3]), 0.0)
                        out.write(f'   {val:.16f}     \n')
                    for j in range(1, 39):
                        val = sum_map.get((st_i, st_k, o_chan[j][:3]), 0.0)
                        out.write(f'   {val:.16f}     \n')

            for i in range(1, 22):
                st_i = o_chan[i][:3]
                for k in range(1, 22):
                    st_k = o_chan[k][:3]
                    out.write(f'Target-H2O initial & final j, ka, kc {st_i[0]} {st_i[1]} {st_i[2]} {st_k[0]} {st_k[1]} {st_k[2]}\n')
                    out.write('Summed Cross-Sections for 38 para and 38 ortho Quencher-H2O\n')
                    for j in range(1, 39):
                        val = sum_map.get((st_i, st_k, p_chan[j][:3]), 0.0)
                        out.write(f'   {val:.16f}     \n')
                    for j in range(1, 39):
                        val = sum_map.get((st_i, st_k, o_chan[j][:3]), 0.0)
                        out.write(f'   {val:.16f}     \n')

        t1 = time.time()
        print(f"  [{folder_name}] -> Wrote {out_file} in {t1 - t0:.2f}s.")

    print("===================================================================")
    print("Summed Cross-Section Computation Complete! MQCT_data_1..6 written.")
    print("===================================================================")

if __name__ == '__main__':
    main()
