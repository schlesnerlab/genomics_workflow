raw_data: aligned files (bam/cram) have to be in the format sample_name.bam/cram

GC biased samples have to be calculated by yourself. Not provided. One sample name per line


'''
1. Zu allererst muss miniconda installiert werden; Linux installer file ist hinterlegt (install file in scripts_setup, sonst hier https://docs.conda.io/en/latest/miniconda.html#linux-installers)!
    bash Miniconda3***.sh

2. Conda env von scrtips_setup/sankemake in miniconda3/envs/snakemake verschieben. Conda env aktivieren

3. In miniconda3/envs/snakemake/bin/snakemake und miniconda3/envs/snakemake/bin/snakemake-bash-completion den Pfad zu Python3.11 entsprechend anpassen, dass er als absoluter Pfad auf das 3.11 python Paket im env zielt

4. In sarek config file anzupassen (nf-core-sarek-3.2.3/workflow/nextflow.config):
- CPU
- Memory
- Max. Laufzeit

directory work kann über die command line spezifiziert werden: -work-dir --> muss angepasst werden!!!

Außerdem müssen die sarek_reference Pfade extra aufgeführt werden, sollten die references wo anders liegen! (igenomes.config)

5. Daten in data/fq laden und samplesheet erstellen (bash scripts_setup create_samplesheet.sh)

6. --cores und --resources mem_gb in workflow Kommando anpassen

7. Annotation in reclibration steps von snps und indels anpassen (-an Parameter)

8. Bei der Verarbeitung von Exomdatensätzen müssen die Intervallisten entsprechend angepasst werden. Außerdem muss sarek entsprechend um --wes erweitert werden

9. TMPDIR für sarek auf /tmp im Cluster oder auf tmp im Arbeitsverzeichnis setzen. Ansonsten schmiert fastqc ab! TMPDIR="/tmp/" / "/hpc/gpfs2/home/u/frajonas/ALS_workflow/tmp/"

10. Folgendes zu verändern für korrekter singularity / nextflow setup::
    - Add to ~/.bashrc export SINGULARITY_TMPDIR=/tmp , TMPDIR=/tmp , SINGULARITY_CACHEDIR=/tmp and substitute singularity_tmpdir with directory you like
    - Add the following to nextflow.config:

        process.executor = "slurm"
        process.queue = "epyc"
        executor.$slurm.queueSize = 5
        executor.$slurm.submitRateLimit = "60/1min"
        executor.$slurm.pollInterval = "1 min"
        process.clusterOptions = "--account "bioinf" --mail-type "FAIL" --mail-user "jonas1.frank@uni-a.de" --output "slurm_log/%x-%j.out""

        // Overwrite epyc queue for markduplicates with epyc-mem
        process {
                withName: "GATK4_MARKDUPLICATES|GATK4_MARKDUPLICATESSPARK" {
                    queue         = "epyc-mem"
        }}
        
        singularity {
                enabled = true
                autoMounts = true
                // runOptions = "-B $SINGULARITY_TMPDIR:/tmp -B $SINGULARITY_TMPDIR:/scratch"  // deprecated, because I dont want to write it there, but instead to the /tmp of the node where the job was submitted to.
                runOptions = "--no-mount tmp -B /tmp -B /hpc/gpfs2/home/u/frajonas/miniconda3/envs/alsexom/bin/unsquashfs:/usr/bin/unsquashfs"
                // Used to allow Singularity to access bashrc variables
                envWhitelist = ["SINGULARITY_TMPDIR","SINGULARITY_CACHEDIR","TMPDIR"]
        }
        // This option defines that the directory specified under TMPDIR is used to store all temporary files and only the final result file is copied to the work_dir
        process.scratch = true

11. Workflow starten --> bind anpassen, sodass unter singularity-args Ordner mit references abgelegt ist!
nohup snakemake --use-singularity --latency-wait 10000000 --cores 39 --resources mem_mb=120000 --config memory=120 --default-resources "tmpdir=/tmp" --singularity-args "--bind /home/frajonas/daten" 
## if executed on a cluster (memory = sarek memory):
# snakemake --profile /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/ALS_workflow/scripts_setup/snakemake_profile_cookiecutter/ --snakefile ALS_workflow/Snakefile_hg38
## if necessary, multiple binds are possible (e.g.: "-B /r:/d -B /t:/d/r"). Order is important!
'''