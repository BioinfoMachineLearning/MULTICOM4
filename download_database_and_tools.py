#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
import os
import re
import glob
import subprocess, argparse

def makedir_if_not_exists(directory):
    if not os.path.exists(directory):
        os.makedirs(directory)
    directory = os.path.abspath(directory)
    return directory

def rm_if_exists(directory):
    if os.path.exists(directory):
        directory = os.path.abspath(directory)
        if os.path.isdir(directory):
            os.system("rm -r "+directory)
        else:
            os.system("rm "+directory)

def direct_download(tool, address, tools_dir):  ####Tools don't need to be configured after downloading and configuring
    os.chdir(tools_dir)
    tool_dir = os.path.join(tools_dir, tool)
    if not os.path.exists(tool_dir):
        rm_if_exists(tool_dir)
        os.system("wget "+address)
        print("Decompressing "+tool_dir)
        os.system("tar -zxf "+tool+".tar.gz && rm "+tool+".tar.gz")
        os.system("chmod -R 755 "+tool_dir)
        print("Downloading "+tool_dir+"....Done")
    else:
        print(tool+" has been installed "+tool_dir+"....Skip....")


def build_esl_sfetch_index(fasta_file, esl_sfetch):
    """Build the .ssi index DeepMSA2 needs for a jackhmmer/hmmsearch database.

    AlphaFold's download scripts do not build these, and DeepMSA2 (dMSA and qMSA)
    stops with "ssi index file missing" without them. The databases that ship from
    this script, such as Metaclust, already carry their .ssi.
    """
    if not os.path.exists(fasta_file):
        print(f"Cannot find {fasta_file}, skipping its .ssi index....")
        return
    if os.path.exists(fasta_file + ".ssi"):
        print(f"{fasta_file}.ssi has been built....Skip....")
        return
    print(f"Building {fasta_file}.ssi (this takes a while for a large database)")
    os.system(f"{esl_sfetch} --index {fasta_file}")


def link_hhblits_db_names(db_prefix):
    """Add the <db>_a3m_db / <db>_hhm_db names for an ffindex HH-suite database.

    DeepMSA2's bundled hhblits looks for those names. Databases of the older
    releases, uniclust30_2018_08 among them, carry both; UniRef30_2023_02 as
    distributed carries only <db>_a3m.ffdata, so qMSA fails without these links.
    """
    for db_type in ['a3m', 'hhm']:
        ffdata = f"{db_prefix}_{db_type}.ffdata"
        linkname = f"{db_prefix}_{db_type}_db"
        if not os.path.exists(ffdata):
            print(f"Cannot find {ffdata}, skipping its {db_type}_db link....")
            continue
        if os.path.exists(linkname):
            print(f"{linkname} has been linked....Skip....")
            continue
        os.symlink(os.path.basename(ffdata), linkname)
        print(f"Linked {linkname} -> {os.path.basename(ffdata)}")


def configure_alphafold_databases(afdb_dir, tools_dir):
    """Add what MULTICOM4 needs on top of the AlphaFold2/AlphaFold-Multimer databases."""

    # (a) .ssi indexes for the DeepMSA2 jackhmmer / hmmsearch databases
    esl_sfetch = os.path.join(tools_dir, 'DeepMSA2/bin/dMSA/bin/esl-sfetch')
    if os.path.exists(esl_sfetch):
        build_esl_sfetch_index(os.path.join(afdb_dir, 'uniref90/uniref90.fasta'), esl_sfetch)
        build_esl_sfetch_index(os.path.join(afdb_dir, 'mgnify/mgy_clusters_2023_02.fa'), esl_sfetch)
    else:
        print(f"Cannot find {esl_sfetch}, skipping the .ssi indexes....")

    # (b) the hhblits database names DeepMSA2 expects for UniRef30
    link_hhblits_db_names(os.path.join(afdb_dir, 'uniref30/UniRef30_2023_02'))

    # (c) the newer PDB70, used by the default_pdb70_new predictor
    pdb70_newest_dir = os.path.join(afdb_dir, 'pdb70_newest')
    if os.path.exists(os.path.join(pdb70_newest_dir, 'pdb70_a3m.ffdata')):
        print("pdb70_newest has been installed " + pdb70_newest_dir + "....Skip....")
    else:
        print("Download pdb70_newest\n")
        makedir_if_not_exists(pdb70_newest_dir)
        os.chdir(pdb70_newest_dir)
        os.system("wget -c https://wwwuser.gwdg.de/~compbiol/data/hhsuite/databases/hhsuite_dbs/pdb70_from_mmcif_latest.tar.gz")
        print("Decompressing " + pdb70_newest_dir)
        os.system("tar -zxf pdb70_from_mmcif_latest.tar.gz && rm pdb70_from_mmcif_latest.tar.gz")
        print("Downloading " + pdb70_newest_dir + "....Done")


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--multicom4db_dir', type=str, required=True)
    parser.add_argument('--afdb_dir', type=str, required=True,
                        help='the AlphaFold2/AlphaFold-Multimer database directory, the same one passed to configure.py')
    args = parser.parse_args()

    # Set directory of multicom databases and tools
    install_dir = os.path.dirname(os.path.realpath(__file__))
    database_dir = os.path.abspath(args.multicom4db_dir)
    afdb_dir = os.path.abspath(args.afdb_dir)
    tools_dir = os.path.join(install_dir, "tools")
    af_dir = os.path.join(tools_dir, "alphafold-v2.3.2")
    bin_dir = os.path.join(install_dir, "bin")
    log_dir = os.path.join(install_dir, "installation/log")
    makedir_if_not_exists(database_dir)
    makedir_if_not_exists(tools_dir)
    makedir_if_not_exists(bin_dir)
    makedir_if_not_exists(log_dir)

    print("MULTICOM4 database path : "+ database_dir)
    print("AlphaFold database path : "+ afdb_dir)
    print("MULTICOM4 tool path : "+ tools_dir)

    ### (1) Download basic tools
    os.chdir(tools_dir)
    tools_lst = ["DockQ", "mmalign", "tmalign", "pairwiseQA", "tmscore", "DeepMSA2", "hhsuite-3.2.0", "afsample", "Dense-Homolog-Retrieval"]
    for tool in tools_lst:
        logfile = os.path.join(log_dir, tool + '.done')
        if os.path.exists(logfile):
            print(os.path.join(log_dir, tool) +" installed....skip")
        else:
            runfile = os.path.join(log_dir, tool + '.running')
            os.system(f"touch {runfile}")
            address = "http://sysbio.rnet.missouri.edu/multicom_cluster/multicom3_db_tools/tools/"+tool+".tar.gz"
            direct_download(tool, address, tools_dir)
            os.system(f"mv {runfile} {logfile}")
            print(os.path.join(log_dir, tool) + " installed")

    ### (2) Download databases
    os.chdir(database_dir)

    #### Download db_lst
    db_lst = ["af_pdbs","Metaclust_2018_06","myg_uniref100_04_2020","pdb_complex_2024","pdb_sort90_2024","string","uniprot2pdb","DHR_DATABASE","JGIclust","foldseek_databases"]
    for db in db_lst:
        print("Download "+db)
        if os.path.exists(os.path.join(database_dir, db)):
            continue
        direct_download(db,"http://sysbio.rnet.missouri.edu/multicom_cluster/multicom3_db_tools/databases/"+db+".tar.gz",database_dir)

    #### Download uniclust30_2018_08_hhsuite
    print("Download uniclust30_2018_08_hhsuite\n")
    if not os.path.exists(os.path.join(database_dir, 'uniclust30_2018_08')):
        direct_download("uniclust30_2018_08_hhsuite","https://gwdu111.gwdg.de/~compbiol/uniclust/2018_08/uniclust30_2018_08_hhsuite.tar.gz",database_dir)

    #### Download pdb_release_date_filtered.csv
    os.chdir(database_dir)
    if not os.path.exists("pdb_release_date_filtered.csv"):
        os.system("wget http://sysbio.rnet.missouri.edu/multicom_cluster/multicom3_db_tools/databases/pdb_release_date_filtered.csv")

    ### (3) Add what MULTICOM4 needs on top of the AlphaFold databases
    configure_alphafold_databases(afdb_dir, tools_dir)

    ### (4) copy the alphafold-addon scripts
    alphafold_addon_dir = os.path.join(install_dir, 'alphafold_addon')
    if not os.path.exists(alphafold_addon_dir):
        raise Exception(f"Cannot find alphafold_addon_dir: {alphafold_addon_dir}")
    
    src_to_trg_dict = {'customized/data_custom': 'alphafold/data_custom',
                        'customized/run_alphafold_custom.py': 'run_alphafold_custom.py',
                        'customized/run_alphafold_multimer_custom.py': 'run_alphafold_multimer_custom.py',
                        'default/run_alphafold_pre.py': 'run_alphafold_pre.py',
                        }

    for srcfile in src_to_trg_dict:
        trgfile = os.path.join(af_dir, src_to_trg_dict[srcfile])
        if os.path.exists(trgfile):
            os.system(f'rm -rf {trgfile}')
        os.system(f"cp -r {os.path.join(alphafold_addon_dir, srcfile)} {trgfile}")

    print("\nConfiguration....Done")
