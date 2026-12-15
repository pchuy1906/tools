source /usr/workspace/pham20/python-envs/rzgenie/bin/activate

cat > aaa.py << EOF
import os
import sys
import utils
import subprocess

atom_types_global = ["C","H","N","O"]
use_conjugate = True

n_md_frame = 50000
n_md_step = n_md_frame * 5
if n_md_frame <= 5000:
    n_print = 5
else:
    n_print = (n_md_frame // 5000) * 5
n_vasp = (n_md_frame * 5) // n_print

folders = [f for f in os.listdir('.') if os.path.isdir(f) and not f.startswith('gas_')]

def sort_folders(f):
    if f in ['co_Temp_6500']:
        priority = 0
    elif f.startswith('sys_'):
        priority = 1
    elif f == 'condensed_TATB_extreme_2000K_2.5gcm3':
        priority = 2
    elif f == 'condensed_llm105_ambient_0GPa' or f == 'condensed_TATB_ambient_0GPa':
        priority = 3
    elif f.startswith('vcopt_llm105_'):
        priority = 4
    else:
        priority = 5

    return (priority, f)

folders = sorted(folders, key=sort_folders)


original_dir = os.getcwd()
print(original_dir)

if len(folders) == 0:
    utils.copy_md_folders(original_dir)

job_status = []
for folder in folders:
    p_gpa, t_k = utils.get_p_t(folder)
    sfolder = f"{folder}/run-1"
    file_job_lmp = "job_lmp.sh"
    file_job_lmp_full = f"{sfolder}/{file_job_lmp}"

    # job submitted --> {file_job_lmp_full} exists
    if not os.path.isfile(file_job_lmp_full):

        nnodes = utils.get_total_nodes()
        if nnodes < utils.max_allow_nodes:

            utils.write_file_job_lmp(file_job_lmp=file_job_lmp_full)
            if "vcopt_aniso" in folder:
                utils.write_lammps_input_vcopt_aniso(atom_types_global, p_gpa=p_gpa, file_lmp_input=f"{sfolder}/in.lammps", nstep=n_md_step)
            elif "vcopt_tri" in folder:
                utils.write_lammps_input_vcopt_tri(atom_types_global, p_gpa=p_gpa, file_lmp_input=f"{sfolder}/in.lammps", nstep=n_md_step)
            elif "minimize" in folder:
                utils.write_lammps_input_minimize(atom_types_global, p_gpa=p_gpa, file_lmp_input=f"{sfolder}/in.lammps", nstep=n_md_step)
            elif "min_vc_1" in folder:
                utils.write_lammps_input_avc(atom_types_global, p_gpa=p_gpa, file_lmp_input=f"{sfolder}/in.lammps", nstep=n_md_step, nloop=50)
            else:
                utils.write_lammps_input_md(atom_types_global, n_md_step, temp= t_k, n_print=n_print, file_lmp_input=f"{sfolder}/in.lammps")

            original_dir = os.getcwd()
            try:
                os.chdir(sfolder)
                result = subprocess.run(["sbatch", file_job_lmp], capture_output=True, text=True)
                if result.returncode != 0:
                    print(f"Error submitting job: {result.stderr}")
            finally:
                os.chdir(original_dir)

            print(f"{folder}  {p_gpa} {t_k}  -----> submit lmp now")
            job_status.append("submitted")
        else:
            print(f"{nnodes} nodes are running. Exit now")
            sys.exit()

nnodes = utils.get_total_nodes()
if nnodes >= utils.max_allow_nodes:
    print(f"{nnodes} nodes are running. Exit now")
    sys.exit()


job_status = []
for folder in folders:
    sfolder = f"{folder}/run-1"
    file_job_done_lmp = f"{folder}/run-1/job_done_lmp"
    folder_vasp = f"{sfolder}/VASP"


    # job lammps done --> {file_job_done_lmp} exist
    # no vasp yet --> {folder_vasp} doesn't exist
    if os.path.isfile(file_job_done_lmp) and not os.path.exists(folder_vasp):

        nnodes = utils.get_total_nodes()
        if nnodes < utils.max_allow_nodes:

            original_dir = os.getcwd()
            try:
                os.makedirs(folder_vasp, exist_ok=True)
                os.chdir(folder_vasp)
                utils.write_poscar(atom_types_global, file_dump="../dump_xyz_vxyz")
                utils.write_potcar(file_poscar="POSCAR")
                utils.write_kpoints()
                utils.write_incar("PBE", path="./", use_conjugate=use_conjugate)
                utils.write_incar("SCAN", path="./", use_conjugate=use_conjugate)
                file_job_vasp = "job_vasp.sh"
                utils.write_job_vasp(file_job_vasp)
                print(f"{folder}    -----> submit vasp now")
                result = subprocess.run(["sbatch", file_job_vasp], capture_output=True, text=True)
                job_id = result.stdout.strip().split()[-1]
                # Writes the ID to a file named JOB_ID
                with open("JOB_ID", "w") as f:
                    f.write(job_id + "\n")
                if result.returncode != 0:
                    print(f"Error submitting job: {result.stderr}")
            finally:
                os.chdir(original_dir)
        else:
            print(f"{nnodes} nodes are running. Exit now")
            sys.exit()


nnodes = utils.get_total_nodes()
if nnodes >= utils.max_allow_nodes:
    print(f"{nnodes} nodes are running. Exit now")
    sys.exit()


job_status = []
for folder in folders:
    sfolder = f"{folder}/run-1"
    folder_vasp = f"{sfolder}/VASP"
    file_job_done_vasp = f"{folder_vasp}/job_done_vasp"
    file_xyzf = "VASP_2_ChIMES.xyzf"
    file_output_xyzf_full = f"{folder_vasp}/{file_xyzf}"

    if os.path.isfile(file_job_done_vasp) and not os.path.isfile(file_output_xyzf_full):
        original_dir = os.getcwd()
        try:
            os.chdir(folder_vasp)
            utils.write_xyzf()
            utils.clean_vasp()
        finally:
            os.chdir(original_dir)

    if os.path.isfile(file_output_xyzf_full):
        print(f"{folder}    -----> DONE")
    else:
        print(f"{folder}    -----> waiting")


folder_list = [
    "condensed_llm105_ambient_0GPa",
    "condensed_TATB_ambient_0GPa",
    "condensed_TATB_extreme_2000K_2.5gcm3",
    "condensed_TATB_extreme_3000K_3.0gcm3",
    "condensed_TATB_extreme_4000K_3.5gcm3",
    "condensed_TATB_extreme_5000K_4.0gcm3"
]


for folder in folder_list:
    file_poscar = f"{folder}/run-1/VASP/POSCAR"
    if not os.path.isfile(file_poscar):
        raise FileNotFoundError(f"Missing POSCAR file: {file_poscar}")

    gas_folder = f"gas_{folder}"
    file_job_done_vasp = f"{gas_folder}/job_done_vasp"
    file_xyzf = "VASP_2_ChIMES.xyzf"
    num_mols_default = 5

    original_dir = os.getcwd()

    nnodes = utils.get_total_nodes()
    if nnodes < utils.max_allow_nodes:

        if not os.path.exists(gas_folder):
            try:
                os.makedirs(gas_folder, exist_ok=True)
                os.chdir(gas_folder)
                num_mols = utils.extract_and_save_top_molecules(poscar_path=f"../{file_poscar}", cutoff=1.6, num_mols=num_mols_default)
                if num_mols > 0:
                    for i in range(num_mols):
                        vasp_folder = f"VASP_{i+1}"
                        utils.write_potcar(file_poscar=f"{vasp_folder}/POSCAR", path=vasp_folder)
                        utils.write_kpoints(path=vasp_folder)
                        utils.write_incar("PBE", path=vasp_folder, use_conjugate=use_conjugate)
                        utils.write_incar("SCAN", path=vasp_folder, use_conjugate=use_conjugate)
                    file_job_vasp = "job_vasp.sh"
                    utils.write_job_vasp(file_job_vasp, multiple_folder=True)
                    print(f"{gas_folder}    -----> submit vasp now")
                    result = subprocess.run(["sbatch", file_job_vasp], capture_output=True, text=True)
                    if result.returncode != 0:
                        print(f"Error submitting job: {result.stderr}")
            finally:
                os.chdir(original_dir)
        else:
            if os.path.isfile(file_job_done_vasp):
                print(f"{gas_folder}    -----> DONE")

                os.chdir(gas_folder)

                vasp_folders = [f for f in os.listdir('.') if os.path.isdir(f) and f.startswith('VASP_')]
                print(vasp_folders)

                for vasp_folder in vasp_folders:
                    file_xyzf = "VASP_2_ChIMES.xyzf"
                    file_output_xyzf_full = f"{vasp_folder}/{file_xyzf}"
                    if not os.path.isfile(file_output_xyzf_full):
                        utils.write_xyzf(file_VASP_OUTCAR="OUTCAR", file_VASP_POSCAR="POSCAR", cell_type="NON_ORTHO", export_stress=False, path=vasp_folder)
                        utils.clean_vasp(path=vasp_folder)

                os.chdir(original_dir)

            else:
                print(f"{gas_folder}    -----> waiting")

EOF

export PYTHONPATH=~/tools/others/ChIMES_Iterative:$PYTHONPATH

python aaa.py

rm -rf aaa.py
