version 1.0

## SLOW version: one task walks through the assembly, one sequence after another.
## Sequences whose best alignment to the reference is on the minus strand are reverse-complemented.

workflow OrientAssemblySlow {
  meta {
    description: "Orient every sequence of an assembly FASTA to a reference (slow: one sequence after another in a single task)."
  }

  input {
    File assembly_fasta
    File reference_fasta = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"

    # alt/random/unplaced contigs are dropped
    String chrom_regex = "^chr([0-9]+|X|Y|M)$"
    Int min_primary_chroms = 22

    String preset = "asm5"
    String minimap2_args = "-c"
    Int min_mapq = 20
    Int min_block = 10000
    Float mixed_frac = 0.2
    Boolean validate = true

    String docker_image = "staphb/minimap2:2.28"
    Int threads = 8
    Int mem_gb = 32
    Int index_mem_gb = 32
  }

  call PrepareReference {
    input:
      reference_fasta = reference_fasta,
      chrom_regex = chrom_regex,
      min_primary_chroms = min_primary_chroms,
      preset = preset,
      docker_image = docker_image,
      threads = threads,
      mem_gb = index_mem_gb
  }

  call OrientSequences {
    input:
      fasta = assembly_fasta,
      ref_index = PrepareReference.index,
      preset = preset,
      minimap2_args = minimap2_args,
      min_mapq = min_mapq,
      min_block = min_block,
      mixed_frac = mixed_frac,
      validate = validate,
      docker_image = docker_image,
      threads = threads,
      mem_gb = mem_gb
  }

  output {
    File oriented_fasta = OrientSequences.oriented_fasta
    File orientation_table = OrientSequences.orientation_table
    File kept_reference_names = PrepareReference.kept_names
  }
}

# Shared tasks (identical in orient_slow.wdl and orient_fast.wdl)

## Keep the reference sequences matching chrom_regex and build the minimap2 index once.
task PrepareReference {
  input {
    File reference_fasta
    String chrom_regex
    Int min_primary_chroms
    String preset
    String docker_image
    Int threads
    Int mem_gb
  }
  Int disk_gb = ceil(size(reference_fasta, "GB") * 4) + 30

  command <<<
    set -euo pipefail
    export LC_ALL=C

    : > kept_chroms.txt
    gzip -cdf "~{reference_fasta}" | awk -v re='~{chrom_regex}' '
      /^>/ { name = substr($1, 2); keep = (name ~ re); if (keep) print name >> "kept_chroms.txt" }
      keep { print }
    ' > reference.primary.fa

    n=$(wc -l < kept_chroms.txt)
    echo "kept $n reference sequences matching '~{chrom_regex}':"
    tr '\n' ' ' < kept_chroms.txt
    echo
    if [ "$n" -lt ~{min_primary_chroms} ]; then
      echo "ERROR: only $n reference sequences match '~{chrom_regex}' (need at least ~{min_primary_chroms})." >&2
      echo "Check chrom_regex against the sequence names in the reference FASTA." >&2
      exit 1
    fi

    minimap2 -x ~{preset} -t ~{threads} -d reference.mmi reference.primary.fa
  >>>

  output {
    File index = "reference.mmi"
    File kept_names = "kept_chroms.txt"
  }

  runtime {
    docker: docker_image
    cpu: threads
    memory: "~{mem_gb} GB"
    disks: "local-disk ~{disk_gb} SSD"
  }
}

## Per sequence: align, decide, reverse-complement if the minus strand wins, check, write.
task OrientSequences {
  input {
    File fasta
    File ref_index
    String preset
    String minimap2_args
    Int min_mapq
    Int min_block
    Float mixed_frac
    Boolean validate
    String docker_image
    Int threads
    Int mem_gb
  }
  Int disk_gb = ceil(size(fasta, "GB") * 8) + ceil(size(ref_index, "GB") * 2) + 30

  command <<<
    set -euo pipefail
    export LC_ALL=C

    # one file per sequence
    mkdir seqs
    gzip -cdf "~{fasta}" | awk '
      /^>/ { if (out != "") close(out); out = sprintf("seqs/%08d.fa", ++n) }
      out != "" { print > out }
    '
    if ! compgen -G "seqs/*.fa" > /dev/null; then
      echo "ERROR: no sequences found in the input FASTA" >&2
      exit 1
    fi

    # PAF -> best_ref, plus, minus, orientation, flag
    decide() {
      awk -F'\t' -v mq=~{min_mapq} -v mb=~{min_block} -v mf=~{mixed_frac} '
        NF >= 12 && $12 + 0 >= mq && $11 + 0 >= mb { m[$6 SUBSEP $5] += $10; tot[$6] += $10 }
        END {
          best = ""
          for (t in tot)
            if (best == "" || tot[t] > tot[best] || (tot[t] == tot[best] && t < best)) best = t
          if (best == "") { print ".\t0\t0\t.\tunaligned"; exit }
          p = m[best SUBSEP "+"] + 0; q = m[best SUBSEP "-"] + 0
          lo = (p < q) ? p : q
          printf "%s\t%.0f\t%.0f\t%s\t%s\n", best, p, q, (q > p ? "-" : "+"), \
                 ((p + q > 0 && lo / (p + q) > mf) ? "mixed" : "ok")
        }' "$1"
    }

    FROM='ACGTRYKMBDHVacgtrykmbdhv'
    TO='TGCAYRMKVHDBtgcayrmkvhdb'      # S, W, N are their own complement

    printf 'seq\tlength\tbest_ref\tplus_matches\tminus_matches\torientation\tflag\taction\tcheck\n' > orientation.tsv
    : > oriented.fa
    : > input_lengths.tsv

    # one sequence after another
    for f in seqs/*.fa; do
      name=$(head -n 1 "$f" | awk '{ print substr($1, 2) }')
      len=$(awk 'NR > 1 { n += length($0) } END { print n + 0 }' "$f")
      printf '%s\t%s\n' "$name" "$len" >> input_lengths.tsv

      if [ "$len" -lt ~{min_block} ]; then
        res=$(printf '.\t0\t0\t.\ttoo_short')       # too short to align
      else
        minimap2 -x ~{preset} -t ~{threads} ~{minimap2_args} "~{ref_index}" "$f" > one.paf
        res=$(decide one.paf)
      fi
      IFS=$'\t' read -r best plus minus orient flag <<< "$res"

      action=KEPT
      check=NA
      if [ "$orient" = "-" ]; then
        action=REVERSE_COMPLEMENTED
        nlines=$(awk 'END { print NR }' "$f")
        width=$(awk 'NR == 2 { print length($0); exit }' "$f")
        {
          head -n 1 "$f"
          if [ "$nlines" -le 2 ]; then
            tail -n +2 "$f" | tr -d '\r\n' | rev | tr "$FROM" "$TO"
          else
            tail -n +2 "$f" | tr -d '\r\n' | rev | tr "$FROM" "$TO" | fold -w "$width"
          fi
          printf '\n'
        } > flipped.fa
        out_len=$(awk 'NR > 1 { n += length($0) } END { print n + 0 }' flipped.fa)
        if [ "$out_len" -ne "$len" ]; then
          echo "ERROR: length of $name changed while flipping ($len -> $out_len)" >&2
          exit 1
        fi
        cat flipped.fa >> oriented.fa

        if [ "~{validate}" = "true" ]; then
          # re-align: should now be on the + strand
          minimap2 -x ~{preset} -t ~{threads} "~{ref_index}" flipped.fa > check.paf
          IFS=$'\t' read -r _b _p _m new_orient _f <<< "$(decide check.paf)"
          if   [ "$new_orient" = "+" ]; then check=OK
          elif [ "$new_orient" = "-" ]; then check=FAIL
          else check=UNCONFIRMED
          fi
        fi
      else
        cat "$f" >> oriented.fa
        # ensure a trailing newline
        if [ -n "$(tail -c 1 "$f")" ]; then printf '\n' >> oriented.fa; fi
      fi

      printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$name" "$len" "$best" "$plus" "$minus" "$orient" "$flag" "$action" "$check" >> orientation.tsv
    done

    # output must have the same names, order and lengths as the input
    awk '/^>/ { if (name != "") print name "\t" len; name = substr($1, 2); len = 0; next }
         { len += length($0) }
         END { if (name != "") print name "\t" len }' oriented.fa > output_lengths.tsv
    if ! cmp -s input_lengths.tsv output_lengths.tsv; then
      echo "ERROR: output sequences differ from input (names, order or lengths)" >&2
      exit 1
    fi

    echo "---- summary ----"
    awk -F'\t' 'NR > 1 { n++; a[$8]++; c[$9]++; f[$7]++ }
      END { printf "sequences: %d\n", n
            for (k in a) printf "  action %s: %d\n", k, a[k]
            for (k in c) printf "  check %s: %d\n", k, c[k]
            for (k in f) printf "  flag %s: %d\n", k, f[k] }' orientation.tsv
  >>>

  output {
    File oriented_fasta = "oriented.fa"
    File orientation_table = "orientation.tsv"
    File input_lengths = "input_lengths.tsv"
  }

  runtime {
    docker: docker_image
    cpu: threads
    memory: "~{mem_gb} GB"
    disks: "local-disk ~{disk_gb} SSD"
  }
}
