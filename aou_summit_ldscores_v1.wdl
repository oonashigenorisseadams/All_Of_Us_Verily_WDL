version 1.0

## SUMMIT LD scores (normal + annotated) on AoU v9 srWGS ACAF, v1 panel definition.
##
## Per panel (one keep file per ancestry):
##   1. filter_chr   : per-chromosome panel from the ACAF pgens
##                     (v1 QC: SNPs only, biallelic, --geno 0.05, --hwe 1e-6 keep-fewhet, --maf 0.01)
##   2. merge_panel  : merge chr1-22 into one genome-wide pgen (SUMMIT read merged/anc_*.pgen)
##   3. make_covar   : FID IID PC1..PC16 from ancestry_preds.tsv (same as aou_cov_summit.ipynb)
##   4. summit_gw    : normal (non-partitioned) genome-wide LD scores
##   5. make_annot   : (only if annot_beds given) per-variant 0/1 annotation matrix in panel pvar order
##   6. summit_annot : annotated LD scores
##
## The merged panels are workflow outputs so they are kept this time.

workflow aou_summit_ldscores_v1 {
  input {
    Array[String] panel_names        # e.g. anc_afr; same order as keep_files
    Array[File] keep_files           # one research_id per line
    Array[String] chroms
    Array[File] pgen_files           # ACAF, same order as chroms
    Array[File] pvar_files
    Array[File] psam_files
    File ancestry_preds
    File plink2

    File summit_env_tar              # conda-pack of /home/jupyter/envs/summit (has summit, pandas, numpy)
    Array[File] annot_beds = []      # GRCh38 BEDs; column name = file basename. Empty = normal scores only

    # SUMMIT settings from the existing anc_*.gw.log runs
    Boolean run_gw = true            # false = skip normal scores (they already exist for these panels)
    Int nvecs = 500                  # normal-score run (matches the existing anc_*.gw.log runs)
    Int annot_nvecs = 1000           # annotated run; the SUMMIT paper used >= 10,000 for multi-component models
    Int n_maf_bins = 10              # within-panel MAF bins added as annotation columns (0 = none)
    Array[String] maf_adjust = ["alleleage"]   # value annotations to standardize within MAF bins (as baseline-LD's MAF_Adj_* columns)
    Int step_size = 512
    Int seed = 20260910
    Int summit_threads = 8
    Int summit_target_mem_gb = 8
    Int summit_memory_gb = 32

    String docker = "ubuntu@sha256:2edbbc5dc405e9612ba3584ce95480277e3eb374407b5505fe26f17df77c7dbc"   # same as filter_ld_panels_v4
    String env_docker = "ubuntu:24.04"   # tasks that run the packed SUMMIT env; SUMMIT's compiled module needs glibc >= 2.38
  }

  Boolean run_annot = length(annot_beds) > 0

  scatter (i in range(length(panel_names))) {
    scatter (j in range(length(chroms))) {
      call filter_chr {
        input:
          panel = panel_names[i],
          chrom = chroms[j],
          pgen = pgen_files[j],
          pvar = pvar_files[j],
          psam = psam_files[j],
          keep = keep_files[i],
          plink2 = plink2,
          docker = docker
      }
    }

    call merge_panel {
      input:
        panel = panel_names[i],
        pgens = filter_chr.pgen_out,
        pvars = filter_chr.pvar_out,
        psams = filter_chr.psam_out,
        plink2 = plink2,
        docker = docker
    }

    call make_covar {
      input:
        panel = panel_names[i],
        keep = keep_files[i],
        ancestry_preds = ancestry_preds,
        docker = env_docker,
        summit_env_tar = summit_env_tar
    }

    if (run_gw) {
      call summit as summit_gw {
        input:
          out_prefix = panel_names[i],
          pgen = merge_panel.pgen,
          pvar = merge_panel.pvar,
          psam = merge_panel.psam,
          covar = make_covar.covar,
          nvecs = nvecs,
          step_size = step_size,
          seed = seed,
          threads = summit_threads,
          target_mem_gb = summit_target_mem_gb,
          memory_gb = summit_memory_gb,
          docker = env_docker,
          summit_env_tar = summit_env_tar
      }
    }

    if (run_annot) {
      call make_annot {
        input:
          panel = panel_names[i],
          pvar = merge_panel.pvar,
          afreq = merge_panel.afreq,
          beds = annot_beds,
          n_maf_bins = n_maf_bins,
          maf_adjust = maf_adjust,
          docker = env_docker,
        summit_env_tar = summit_env_tar
      }

      call summit as summit_annot {
        input:
          out_prefix = panel_names[i] + ".annot",
          pgen = merge_panel.pgen,
          pvar = merge_panel.pvar,
          psam = merge_panel.psam,
          covar = make_covar.covar,
            annot_file = make_annot.annot,
          nvecs = annot_nvecs,
          step_size = step_size,
          seed = seed,
          threads = summit_threads,
          target_mem_gb = summit_target_mem_gb,
          memory_gb = summit_memory_gb,
          docker = env_docker,
        summit_env_tar = summit_env_tar
      }
    }
  }

  output {
    Array[File] panel_pgen = merge_panel.pgen
    Array[File] panel_pvar = merge_panel.pvar
    Array[File] panel_psam = merge_panel.psam
    Array[File] covar_files = make_covar.covar
    Array[File?] gw_ldscores = summit_gw.tarball
    Array[File?] annot_matrices = make_annot.annot
    Array[File?] annot_ldscores = summit_annot.tarball
  }
}

task filter_chr {
  input {
    String panel
    String chrom
    File pgen
    File pvar
    File psam
    File keep
    File plink2
    String docker
    Int threads = 8
    Int memory_gb = 32
  }

  Int disk_gb = ceil(size(pgen, "GB") + size(pvar, "GB") + size(psam, "GB")) + 50

  command <<<
    set -euo pipefail
    cp ~{plink2} ./plink2 && chmod +x ./plink2
    ./plink2 \
      --pgen ~{pgen} --pvar ~{pvar} --psam ~{psam} \
      --keep ~{keep} \
      --snps-only --max-alleles 2 \
      --geno 0.05 \
      --hwe 1e-6 keep-fewhet \
      --maf 0.01 \
      --threads ~{threads} --memory ~{(memory_gb - 4) * 1000} \
      --make-pgen \
      --out ~{panel}.chr~{chrom}
  >>>

  output {
    File pgen_out = "~{panel}.chr~{chrom}.pgen"
    File pvar_out = "~{panel}.chr~{chrom}.pvar"
    File psam_out = "~{panel}.chr~{chrom}.psam"
    File log = "~{panel}.chr~{chrom}.log"
  }

  runtime {
    docker: docker
    cpu: threads
    memory: "~{memory_gb} GB"
    disks: "local-disk ~{disk_gb} SSD"
    preemptible: 1
  }

  meta {
    description: "Per-chromosome v1 panel from the ACAF pgen."
  }

  parameter_meta {
    keep: "One research_id per line (matches the ACAF psam IID)."
  }
}

task merge_panel {
  input {
    String panel
    Array[File] pgens
    Array[File] pvars
    Array[File] psams
    File plink2
    String docker
    Int threads = 8
    Int memory_gb = 32
  }

  Int disk_gb = ceil(3 * (size(pgens, "GB") + size(pvars, "GB"))) + 30

  command <<<
    set -euo pipefail
    cp ~{plink2} ./plink2 && chmod +x ./plink2
    PG=(~{sep=" " pgens})
    PV=(~{sep=" " pvars})
    PS=(~{sep=" " psams})
    mkdir -p parts
    : > merge_list.txt
    for k in "${!PG[@]}"; do
      ln -s "${PG[$k]}" "parts/p${k}.pgen"
      ln -s "${PV[$k]}" "parts/p${k}.pvar"
      ln -s "${PS[$k]}" "parts/p${k}.psam"
      echo "parts/p${k}" >> merge_list.txt
    done
    ./plink2 \
      --pmerge-list merge_list.txt pfile \
      --threads ~{threads} --memory ~{(memory_gb - 4) * 1000} \
      --make-pgen --freq \
      --out ~{panel}
  >>>

  output {
    File pgen = "~{panel}.pgen"
    File pvar = "~{panel}.pvar"
    File psam = "~{panel}.psam"
    File afreq = "~{panel}.afreq"
    File log = "~{panel}.log"
  }

  runtime {
    docker: docker
    cpu: threads
    memory: "~{memory_gb} GB"
    disks: "local-disk ~{disk_gb} SSD"
    preemptible: 1
  }
}

task make_covar {
  input {
    String panel
    File keep
    File ancestry_preds
    File summit_env_tar
    String docker
  }

  command <<<
    set -euo pipefail
    mkdir -p env && tar -xzf ~{summit_env_tar} -C env
    export PATH="$PWD/env/bin:$PATH"   # put the packed env first; no activate (it trips set -u)
    export LD_LIBRARY_PATH="$PWD/env/lib:${LD_LIBRARY_PATH:-}"
    conda-unpack
    python3 <<'EOF'
import ast
import pandas as pd

keep = {int(x) for x in open("~{keep}").read().split()}
anc = pd.read_csv("~{ancestry_preds}", sep="\t", usecols=["research_id", "pca_features"])
anc["research_id"] = anc["research_id"].astype("int64")
sub = anc[anc["research_id"].isin(keep)].copy()

missing = len(keep - set(sub["research_id"]))
assert missing == 0, f"{missing} keep IDs not found in ancestry_preds"

pcs = pd.DataFrame(sub["pca_features"].apply(ast.literal_eval).tolist(), index=sub.index)
assert pcs.shape[1] == 16, f"expected 16 PCs, got {pcs.shape[1]}"
pcs.columns = [f"PC{i + 1}" for i in range(16)]
assert pcs.notna().all().all(), "non-finite PC values"

cov = pd.concat([pd.DataFrame({"FID": 0, "IID": sub["research_id"]}), pcs], axis=1)
cov.to_csv("pcs16_~{panel}.txt", sep="\t", index=False)
print("~{panel} covar rows:", len(cov))
EOF
  >>>

  output {
    File covar = "pcs16_~{panel}.txt"
  }

  runtime {
    docker: docker
    cpu: 2
    memory: "16 GB"
    disks: "local-disk 20 SSD"
    preemptible: 2
  }
}

task make_annot {
  input {
    String panel
    File pvar
    File afreq
    Array[File] beds
    Int n_maf_bins
    Array[String] maf_adjust
    File summit_env_tar
    String docker
  }

  command <<<
    set -euo pipefail
    mkdir -p env && tar -xzf ~{summit_env_tar} -C env
    export PATH="$PWD/env/bin:$PATH"   # put the packed env first; no activate (it trips set -u)
    export LD_LIBRARY_PATH="$PWD/env/lib:${LD_LIBRARY_PATH:-}"
    conda-unpack
    printf '%s\n' ~{sep=" " beds} > bed_list.txt
    python3 <<'EOF'
import gzip
import os
import re
import numpy as np
import pandas as pd


def read_plink_table(path, usecols):
    n_meta = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                n_meta += 1
            else:
                break
    t = pd.read_csv(path, sep="\t", skiprows=n_meta, dtype={"#CHROM": str})
    return t[usecols]


v = read_plink_table("~{pvar}", ["#CHROM", "POS", "ID"])
v.columns = ["CHR", "BP", "SNP"]
v["CHR"] = v["CHR"].str.replace(r"^chr", "", regex=True)
bp0 = v["BP"].to_numpy(dtype=np.int64) - 1          # 0-based, to compare with BED
chrom_idx = {c: np.flatnonzero(v["CHR"].to_numpy() == c) for c in v["CHR"].unique()}

out = pd.DataFrame({"CHR": v["CHR"], "BP": v["BP"], "SNP": v["SNP"],
                    "base": np.ones(len(v), dtype=np.int8)})


def read_bed(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:                    # skip track/browser/# lines
        rows = [l.rstrip("\n").split("\t")[:4] for l in fh
                if l.strip() and not l.startswith(("#", "track", "browser"))]
    width = min(len(r) for r in rows)
    b = pd.DataFrame([r[:width] for r in rows])
    b[0] = b[0].str.replace(r"^chr", "", regex=True)
    b[1] = b[1].astype(np.int64)
    b[2] = b[2].astype(np.int64)
    is_value = width >= 4 and pd.to_numeric(b[3], errors="coerce").notna().all()
    if is_value:
        b[3] = b[3].astype(float)
    return b, is_value


beds = [b for b in open("bed_list.txt").read().split("\n") if b]
for bed in beds:
    name = re.sub(r"\.bed(\.gz)?$", "", os.path.basename(bed))
    b, is_value = read_bed(bed)
    col = np.zeros(len(v), dtype=np.float32 if is_value else np.int8)
    for c, g in b.groupby(0):
        idx = chrom_idx.get(c)
        if idx is None:
            continue
        g = g.sort_values(1)
        s, e = g[1].to_numpy(), g[2].to_numpy()
        pos = bp0[idx]
        if is_value:
            # value of the interval containing the variant (latest-starting one if intervals overlap)
            k = np.searchsorted(s, pos, side="right") - 1
            inside = (k >= 0) & (pos < e[np.clip(k, 0, None)])
            col[idx[inside]] = g[3].to_numpy()[k[inside]]
        else:
            ms, me = [s[0]], [e[0]]                  # merge overlapping intervals
            for a, z in zip(s[1:], e[1:]):
                if a <= me[-1]:
                    me[-1] = max(me[-1], z)
                else:
                    ms.append(a)
                    me.append(z)
            ms, me = np.asarray(ms), np.asarray(me)
            k = np.searchsorted(ms, pos, side="right") - 1
            inside = (k >= 0) & (pos < me[np.clip(k, 0, None)])
            col[idx[inside]] = 1
    out[name] = col
    kind = "value" if is_value else "binary"
    print(f"{name} ({kind}): {int((col != 0).sum())} of {len(v)} variants nonzero")

n_bins = ~{n_maf_bins}
maf_adjust = [a for a in "~{sep="," maf_adjust}".split(",") if a]
f = read_plink_table("~{afreq}", ["ID", "ALT_FREQS"]).set_index("ID")["ALT_FREQS"]
maf = np.minimum(f, 1 - f).reindex(v["SNP"]).to_numpy()
assert not np.isnan(maf).any(), "variants missing from afreq"
bins = pd.qcut(maf, n_bins if n_bins > 0 else 10, labels=False, duplicates="drop")

# MAF-adjust value annotations: within each MAF bin, standardize the variants that have a value
# (mean 0, SD 1); variants without a value stay 0, i.e. the bin average.
for name in maf_adjust:
    assert name in out.columns, f"maf_adjust: no annotation named {name}"
    raw = out[name].to_numpy(dtype=np.float64)
    adj = np.zeros(len(raw), dtype=np.float32)
    has = raw != 0
    for i in range(int(bins.max()) + 1):
        m = has & (bins == i)
        if m.sum() > 1:
            sd = raw[m].std()
            adj[m] = (raw[m] - raw[m].mean()) / sd if sd > 0 else 0.0
    out[name] = adj
    print(f"{name}: MAF-adjusted within {int(bins.max()) + 1} bins "
          f"({int(has.sum())} variants with a value; adjusted range {adj.min():.2f} to {adj.max():.2f})")

if n_bins > 0:
    for i in range(int(bins.max()) + 1):
        out[f"MAFbin{i + 1}"] = (bins == i).astype(np.int8)
    print(f"added {int(bins.max()) + 1} within-panel MAF bins")

out.to_csv("~{panel}.annot.tsv.gz", sep="\t", index=False)
EOF
  >>>

  output {
    File annot = "~{panel}.annot.tsv.gz"
  }

  runtime {
    docker: docker
    cpu: 4
    memory: "48 GB"
    disks: "local-disk 50 SSD"
    preemptible: 2
  }

  meta {
    description: "SUMMIT full annotation table: CHR BP SNP, base, one column per BED (0/1, or the BED's column-4 value for value BEDs), then within-panel MAF bins. Rows in panel pvar order."
  }
}

task summit {
  input {
    String out_prefix
    File pgen
    File pvar
    File psam
    File covar
    File summit_env_tar
    File? annot_file
    Int nvecs
    Int step_size
    Int seed
    Int threads
    Int target_mem_gb
    Int memory_gb
    String docker
  }

  Int disk_gb = ceil(2 * (size(pgen, "GB") + size(pvar, "GB"))) + 50

  command <<<
    set -euo pipefail
    mkdir -p env && tar -xzf ~{summit_env_tar} -C env
    export PATH="$PWD/env/bin:$PATH"   # put the packed env first; no activate (it trips set -u)
    export LD_LIBRARY_PATH="$PWD/env/lib:${LD_LIBRARY_PATH:-}"
    conda-unpack
    mkdir -p geno out
    ln -s ~{pgen} geno/panel.pgen
    ln -s ~{pvar} geno/panel.pvar
    ln -s ~{psam} geno/panel.psam
    summit \
      --geno geno/panel.pgen \
      --covar ~{covar} \
      --nvecs ~{nvecs} \
      --step_size ~{step_size} \
      --impute-method mean \
      --target-mem ~{target_mem_gb} \
      --num-threads ~{threads} \
      --seed ~{seed} \
      ~{if defined(annot_file) then "--annot " else ""}~{annot_file} \
      --out out/~{out_prefix}
    tar -czf ~{out_prefix}.ldscores.tar.gz out
  >>>

  output {
    File tarball = "~{out_prefix}.ldscores.tar.gz"
  }

  runtime {
    docker: docker
    cpu: threads
    memory: "~{memory_gb} GB"
    disks: "local-disk ~{disk_gb} SSD"
    preemptible: 0
    maxRetries: 0
  }

  meta {
    description: "Same SUMMIT arguments as the existing anc_*.gw.log runs; --annot added only for the annotated call. Long tasks (AFR ~24 h normal), so not preemptible."
  }
}
