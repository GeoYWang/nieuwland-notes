cd /mnt/project-files/open-problems/rupert/hypercube-bound/code
python3 nu_pairs_opt.py 6 best_pairs_d5.npz 12 1 > ../logs/nu_pairs_d6.log 2>&1
python3 nu_pairs_opt.py 7 best_pairs_d6.npz 20 1 > ../logs/nu_pairs_d7.log 2>&1
python3 nu_pairs_opt.py 8 best_pairs_d7.npz 16 1 > ../logs/nu_pairs_d8.log 2>&1
