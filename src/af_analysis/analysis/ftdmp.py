"""Scores computed by the external ftdmp program."""

import logging
import os

import pandas as pd

logger = logging.getLogger(__name__)


def read_ftdmp_raw_score(raw_path):
    """Read raw ftdmp score files

    Parameters
    ----------
    raw_path : str
        Path to the raw score file

    Returns
    -------
    raw_score : pandas.DataFrame
        Dataframe containing the raw score data
    """

    with open(raw_path, "r") as filin:
        # extract the header
        header = filin.readline().strip().split()

        # extract the data
        data = filin.readlines()
        # extract the data
        raw_data = [line.strip().split() for line in data]
        data = []
        for line in raw_data:
            data_line = []
            for i, val in enumerate(line):
                if i == 0:
                    data_line.append(val)
                else:
                    data_line.append(float(val))
            data.append(data_line)

        # convert to pandas dataframe
        score_df = pd.DataFrame(data, columns=header)

    return score_df


def extract_ftdmp(
    ftdmp_result_path, score_list=["raw_scoring_results_without_ranks.txt"]
):
    """Read ftdmp output files

    Parameters
    ----------
    ftdmp_result_path : str
        Path to the ftdmp output directory

    Returns
    -------
    my_data : AFData
        object containing the data
    """

    jobs_dir = os.listdir(os.path.join(ftdmp_result_path, "jobs"))
    if len(jobs_dir) > 1:
        logger.warning(f"Two outputs directory founded in {jobs_dir}")

    df_list = []

    for job_dir in jobs_dir:
        local_job_dir = os.path.join(ftdmp_result_path, "jobs", job_dir)

        file_list = os.listdir(local_job_dir)

        for file in file_list:
            if file in score_list:
                logger.info(f"Reading ftdmp score file : {file}")
                local_score = os.path.join(ftdmp_result_path, "jobs", job_dir, file)
                df_list.append(read_ftdmp_raw_score(local_score))

    # my_data.df["ID"] = [
    #     os.path.basename(file_path) if file_path is not None else None
    #     for file_path in my_data.df["pdb"]
    # ]

    # return df_list

    # for df in df_list:
    #     if len(df) == 0:
    #         continue

    #     my_data.df = my_data.df.merge(df, on="ID", how="inner")
    return df_list


def compute_ftdmp(
    my_data,
    ftdmp_path=None,
    out_path="tmp_ftdmp",
    score_list=["raw_scoring_results_without_ranks.txt"],
    env=None,
    keep_tmp=False,
):
    """Compute ftdmp scores

    Parameters
    ----------
    ftdmp_path : str
        Path to the ftdmp output directory

    Returns
    -------
    my_data : AFData
        object containing the data
    """

    import shutil
    import subprocess

    if ftdmp_path is None:
        ftdmp_exe_path = shutil.which("ftdmp-qa-all")
        if ftdmp_exe_path is None:
            logger.warning("Software ftdmp-qa-all not found in PATH")
            return
    else:
        ftdmp_exe_path = os.path.expanduser(os.path.join(ftdmp_path, "ftdmp-qa-all"))

    # Test if pytorch is installed
    try:
        import torch
    except ImportError:
        logger.warning("Pytorch not found, ftdmp will not work")
        return

    if not os.path.exists(out_path):
        os.makedirs(out_path)

    # Check that all pdb files are in the same directory
    if not all(
        os.path.dirname(pdb) == os.path.dirname(my_data.df["pdb"].iloc[0])
        for pdb in my_data.df["pdb"]
    ):
        pdb_run_list = []
        pdb_dir_list = []
        for pdb in my_data.df["pdb"].tolist():
            pdb_dirname = os.path.dirname(pdb)
            if pdb_dirname not in pdb_dir_list:
                pdb_dir_list.append(pdb_dirname)
                pdb_run_list.append([])

            # Add the pdb file to the corresponding directory
            index = pdb_dir_list.index(pdb_dirname)
            pdb_run_list[index].append(pdb)

        logger.info(
            f"For Ftdmp, all PDB files must be in the same directory. Ftdmp will be launched {len(pdb_run_list)} times."
        )
    else:
        # If all pdb files are in the same directory, we can run ftdmp on all of them at once
        pdb_run_list = [my_data.df["pdb"].tolist()]
        logger.info(
            "All PDB files are in the same directory. Ftdmp will be launched once."
        )

    # If the pdb files are not in the same directory, we need to copy them to the out_path

    # pdb_list = [pdb for pdb in my_data.df["pdb"].tolist() if pdb is not None and not pd.isna(pdb)]

    df_list = []
    # print(pdb_run_list)

    for i, pdb_list in enumerate(pdb_run_list):
        logger.info(
            f"Running ftdmp on {len(pdb_list)} PDB files, step {i+1}/{len(pdb_run_list)}"
        )

        # ls MY_AF_DIRECTORY/*.pdb | ~/Documents/Code/ftdmp/ftdmp-qa-all --workdir ftdmp_beta_amyloid_dimer

        cmd = [ftdmp_exe_path, "--workdir", out_path]

        proc = subprocess.Popen(
            cmd,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            env=env,
        )

        # pdb_list = [pdb for pdb in my_data.df["pdb"].tolist() if pdb is not None and not pd.isna(pdb)]
        com_input = "\n".join(pdb_list)
        com_input += "\n"

        stdout_data, stderr_data = proc.communicate(com_input.encode())

        # print(stdout_data)
        # print(stderr_data)

        df_list += extract_ftdmp(ftdmp_result_path=out_path, score_list=score_list)

        if not keep_tmp:
            shutil.rmtree(out_path)

    logger.info("Ftdmp scores computed. Merging data frames.")

    # print(df_list)
    ftdmp_df = pd.DataFrame()

    for df in df_list:
        if len(df) == 0:
            continue

        # Add the ID column to the dataframe
        df["ID"] = df["ID"].astype(str)
        ftdmp_df = pd.concat([ftdmp_df, df], ignore_index=True)

    my_data.df["ID"] = [
        os.path.basename(file_path) if not pd.isna(file_path) else None
        for file_path in my_data.df["pdb"]
    ]
    my_data.df = my_data.df.merge(ftdmp_df, on="ID", how="inner")

    return
