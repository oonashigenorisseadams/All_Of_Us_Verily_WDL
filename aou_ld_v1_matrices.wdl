version 1.0

## aou_ld_panels_v9 — v1 LD matrices: dense LDstore2 .bcor from the v3 panels
##
## WDL port of bin/run_ld_all.sh (the terminal script that built v1). Same commands, same windows, same
## file names; only the scheduling changes: one task per group x chromosome, all run in parallel, instead
## of one serial loop on a single VM.
##
## Per group x chromosome:
##   1. plink2 --export bgen-1.2 bits=8 ref-first        (v3 panel -> BGEN; no other filters)
##   2. bgenix -index, bgenix -list
##   3. windows: [start, start + 10 Mb) starting every 5 Mb from 0 up to the last variant;
##      windows with < 2 variants are skipped; one .z per window, one master file per chromosome
##   4. one LDstore2 call over all windows of the chromosome:
##      ldstore --in-files master.chrN.txt --write-bcor --read-only-bgen --n-threads <cpu> --compression low
##      (no --merge, no --write-bdose)
##
## Outputs per task, named as in the v1 release:
##   bcor/<group>.chrN.<start>_<end>.bcor
##   z/<group>.chrN.<start>_<end>.z
##   logs/master.chrN.txt  logs/ldstore.chrN.log  logs/plink.chrN.log  logs/list.chrN.tsv  logs/chrN.done
##
## Inputs: the v3 panels, one entry per group x chromosome, named <group>.chrN.{pgen,pvar,psam}
## (v1 read them from $WS/oona/proj/aou_ld_panels_v9/filtered/).

workflow aou_ld_v1_matrices {
    input {
        # Parallel arrays, same order: e.g. .../filtered/anc_eur_75k.chr22.pgen
        Array[File] pgen_files
        Array[File] pvar_files
        Array[File] psam_files

        File plink2
        File ldstore        # ldstore_v2.0_x86_64
        File tools          # tar.gz of a conda env with bin/bgenix and bin/time (ld_tools.tgz from v2 works)

        Int window_bp = 10000000
        Int step_bp   = 5000000

        String docker = "ubuntu@sha256:2edbbc5dc405e9612ba3584ce95480277e3eb374407b5505fe26f17df77c7dbc"

        Int cpu             = 16    # run_ld_all.sh default (T=16)
        Int memory_gb       = 104   # check against "Maximum resident set size" in the v1 ldstore.chrN.log files
        Int disk_multiplier = 8     # x PGEN size; the BGEN and all of a chromosome's dense .bcor files sit on disk
        Int disk_pad_gb     = 150
        Int preemptible     = 2     # tries on spot VMs, then on-demand
        Int max_retries     = 1     # also retry failures Cromwell does not count as preemption (e.g. Batch 50002)
    }

    scatter (i in range(length(pgen_files))) {
        call ld_chrom {
            input:
                pgen = pgen_files[i], pvar = pvar_files[i], psam = psam_files[i],
                plink2 = plink2, ldstore = ldstore, tools = tools,
                window_bp = window_bp, step_bp = step_bp,
                docker = docker, cpu = cpu, memory_gb = memory_gb,
                disk_multiplier = disk_multiplier, disk_pad_gb = disk_pad_gb,
                preemptible = preemptible, max_retries = max_retries
        }
    }

    output {
        Array[Array[File]] bcor = ld_chrom.bcor
        Array[Array[File]] z    = ld_chrom.z
        Array[Array[File]] logs = ld_chrom.logs
    }
}

task ld_chrom {
    input {
        File pgen
        File pvar
        File psam
        File plink2
        File ldstore
        File tools
        Int window_bp
        Int step_bp
        String docker
        Int cpu
        Int memory_gb
        Int disk_multiplier
        Int disk_pad_gb
        Int preemptible
        Int max_retries
    }

    Int disk_gb = ceil(size(pgen, "GB") * disk_multiplier) + disk_pad_gb

    command <<<
        set -euo pipefail
        echo "start: $(date -u +%FT%TZ)  nproc: $(nproc)"; df -h . | tail -1

        mkdir -p tools bcor z logs work
        tar -xzf "~{tools}" -C tools
        TL="$PWD/tools/lib"; TIME="$PWD/tools/bin/time"
        cp "~{plink2}"  ./plink2;  chmod 750 ./plink2
        cp "~{ldstore}" ./ldstore; chmod 750 ./ldstore

        # <group>.chrN from the file name, as in run_ld_all.sh ($P.chr$C)
        PGEN="~{pgen}"; PFX="${PGEN%.pgen}"; LABEL="$(basename "$PFX")"
        P="${LABEL%.chr*}"; C="${LABEL##*.chr}"
        case "$C" in ''|*[!0-9]*) echo "cannot read the chromosome from '$LABEL'" >&2; exit 1 ;; esac
        echo "group: $P  chromosome: $C"
        ls -lL "${PFX}.pgen" "${PFX}.pvar" "${PFX}.psam"

        # 1. BGEN (same flags as run_ld_all.sh)
        B="$PWD/work/bgen_${P}.chr${C}"
        ./plink2 --pfile "$PFX" --export bgen-1.2 bits=8 ref-first --threads ~{cpu} --out "$B" \
            > "logs/plink.chr${C}.log" 2>&1
        # 2. index and variant list
        env LD_LIBRARY_PATH="$TL" tools/bin/bgenix -g "$B.bgen" -index > /dev/null 2>&1
        N=$(awk 'NR>2' "$B.sample" | wc -l)
        env LD_LIBRARY_PATH="$TL" tools/bin/bgenix -g "$B.bgen" -list 2>/dev/null \
            | awk '!/^#/ && $1!="alternate_ids"' > "logs/list.chr${C}.tsv"
        echo "samples: $N  variants: $(wc -l < "logs/list.chr${C}.tsv")"

        # 3. windows and master file (same awk as run_ld_all.sh; bgenix -list columns:
        #    alternate_ids rsid chromosome position number_of_alleles first_allele alternative_alleles)
        D="$PWD"
        awk -v P="$P" -v C="$C" -v W=~{window_bp} -v S=~{step_bp} -v N="$N" -v B="$B" -v D="$D" '
        { id[NR]=$2; ch[NR]=$3; pos[NR]=$4; a1[NR]=$6; a2[NR]=$7; if($4>mx) mx=$4; n=NR }
        END{
          m=D"/master.chr"C".txt"; print "z;bgen;bgi;sample;bdose;bcor;ld;n_samples" > m
          for(st=0; st<=mx; st+=S){
            en=st+W; k=0; tag=sprintf("%s.chr%s.%d_%d",P,C,st,en); f=D"/z/"tag".z"
            for(i=1;i<=n;i++) if(pos[i]>=st && pos[i]<en){
              if(k==0) print "rsid chromosome position allele1 allele2" > f
              print id[i], ch[i], pos[i], a1[i], a2[i] > f; k++ }
            if(k>0) close(f)
            if(k>1) printf "%s;%s.bgen;%s.bgen.bgi;%s.sample;%s/bcor/%s.bdose;%s/bcor/%s.bcor;%s/bcor/%s.ld;%d\n",
                      f,B,B,B,D,tag,D,tag,D,tag,N >> m
            else if(k==1) system("rm -f " f)
          }
        }' "logs/list.chr${C}.tsv"
        NW=$(( $(wc -l < "master.chr${C}.txt") - 1 ))
        echo "windows: $NW"

        # 4. LDstore2, one call over all windows of the chromosome
        "$TIME" -v env LD_LIBRARY_PATH="$TL" ./ldstore --in-files "master.chr${C}.txt" --write-bcor --read-only-bgen \
            --n-threads ~{cpu} --compression low > "logs/ldstore.chr${C}.log" 2>&1
        cp "master.chr${C}.txt" logs/

        # every window in the master file must have its .bcor (run_ld_all.sh left this to the log)
        NB=$(ls bcor/*.bcor 2>/dev/null | wc -l)
        if [ "$NB" -ne "$NW" ]; then
            echo "expected $NW .bcor files, found $NB" >&2; tail -20 "logs/ldstore.chr${C}.log" >&2; exit 1
        fi
        rm -f work/*
        touch "logs/chr${C}.done"
        echo "end: $(date -u +%FT%TZ)  ($NW windows, $(grep -oP 'Elapsed.*: \K.*' "logs/ldstore.chr${C}.log"))"
    >>>

    runtime {
        docker: docker
        cpu: cpu
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_gb} SSD"
        preemptible: preemptible
        maxRetries: max_retries
    }

    output {
        Array[File] bcor = glob("bcor/*.bcor")
        Array[File] z    = glob("z/*.z")
        Array[File] logs = glob("logs/*")
    }
}
