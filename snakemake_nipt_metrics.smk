import glob
import os


samples, = glob_wildcards("{sample}.bwa-b37-filtered-idxstats.txt")

rule all:
  input:
    expand("{sample}.nipt_metrics.completed", sample=samples)



rule nipt_metrics:
    input:
        idxstats="{sample}.bwa-b37-filtered-idxstats.txt",
        seqff="{sample}.seqff.txt",
        cwz="{sample}.wisecondor-bowtie2_b37_cwz.csv",
        report="{sample}.wisecondor-bowtie2_b37-report.txt",
        statistics="{sample}.wisecondorx-b37_statistics.txt",
    output:
        "{sample}.nipt_metrics.tsv"
    shell:
        """
        python /resources/scripts/drift_QC/collect_nipt_metrics.py \
          --directory . \
          --prefix {wildcards.sample} \
          --format tsv \
          -o {output}
        """


rule touch_completed:
  output:
    "{sample}.nipt_metrics.completed"
  input:
    rules.nipt_metrics.output
  shell:
    "touch {output}"
