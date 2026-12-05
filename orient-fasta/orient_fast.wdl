version 1.0

## FAST version: the assembly is split into shards that are oriented in parallel,
## then merged in the original order. shard_size_mb = 0 gives one sequence per shard.

workflow OrientAssemblyFast {
  meta {
    description: "Orient every sequence of an assembly FASTA to a reference (fast: shards processed in parallel, merged in the original order)."
  }

  input {
    File assembly_fasta
    File reference_fasta = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"

    # alt/random/unplaced contigs are dropped
    String chrom_regex = "^chr([0-9]+|X|Y|M)$"
    Int min_primary_chroms = 22

    Int shard_size_mb = 200

    String preset = "asm5"
    String minimap2_args = "-c"
    Int min_mapq = 20
    Int min_block = 10000
    Float mixed_frac = 0.2
    Boolean validate = true

    String docker_image = "staphb/minimap2:2.28"
    Int index_threads = 8
    Int index_mem_gb = 32
    Int shard_threads = 4
    Int shard_mem_gb = 24
  }

  call PrepareReference {
    input:
      reference_fasta = reference_fasta,
      chrom_regex = chrom_regex,
      min_primary_chroms = min_primary_chroms,
      preset = preset,
      docker_image = docker_image,
      threads = index_threads,
      mem_gb = index_mem_gb
  }

  call SplitIntoShards {
    input:
      assembly_fasta = assembly_fasta,
      shard_size_mb = shard_size_mb,
      docker_image = docker_image
  }

  scatter (shard in SplitIntoShards.shards) {
    call OrientSequences {
      input:
        fasta = shard,
        ref_index = PrepareReference.index,
        preset = preset,
        minimap2_args = minimap2_args,
        min_mapq = min_mapq,
        min_block = min_block,
        mixed_frac = mixed_frac,
        validate = validate,
        docker_image = docker_image,
        threads = shard_threads,
        mem_gb = shard_mem_gb
    }
  }

  call MergeShards {
    input:
      fasta_parts = OrientSequences.oriented_fasta,
      table_parts = OrientSequences.orientation_table,
      expected_lengths = SplitIntoShards.lengths,
      docker_image = docker_image
  }

  output {
    File oriented_fasta = MergeShards.oriented_fasta
    File orientation_table = MergeShards.orientation_table
    File kept_reference_names = PrepareReference.kept_names
  }
}

## Group the sequences into shards of about shard_size_mb, in file order.
task SplitIntoShards {
  input {
    File assembly_fasta
    Int shard_size_mb
    String docker_image
  }
  Int disk_gb = ceil(size(assembly_fasta, "GB") * 8) + 20

  command <<<
    set -euo pipefail
    export LC_ALL=C
    mkdir shards

    # name and length of every sequence
    gzip -cdf "~{assembly_fasta}" | awk '
      /^>/ { if (name != "") print name "\t" len; name = substr($1, 2); len = 0; next }
      { len += length($0) }
      END { if (name != "") print name "\t" len }' > lengths.tsv
    if [ ! -s lengths.tsv ]; then
      echo "ERROR: no sequences found in the input FASTA" >&2
      exit 1
    fi

    # shard of each sequence
    awk -F'\t' -v target=$(( ~{shard_size_mb} * 1000000 )) '
      BEGIN { shard = 1; acc = 0 }
      { if (acc > 0 && (target == 0 || acc + $2 > target)) { shard++; acc = 0 }
        acc += $2
        print shard }' lengths.tsv > shard_of.txt

    # write the shards
    gzip -cdf "~{assembly_fasta}" | awk '
      BEGIN { while ((getline s < "shard_of.txt") > 0) sh[++total] = s }
      /^>/ { i++
             if (sh[i] != cur) { if (out != "") close(out); cur = sh[i]; out = sprintf("shards/shard_%05d.fa", cur) } }
      out != "" { print > out }'

    echo "$(wc -l < lengths.tsv) sequences -> $(sort -u shard_of.txt | wc -l) shards (target ~{shard_size_mb} Mb each; 0 = one sequence per shard)"
  >>>

  output {
    Array[File] shards = glob("shards/shard_*.fa")
    File lengths = "lengths.tsv"
  }

  runtime {
    docker: docker_image
    cpu: 2
    memory: "4 GB"
    disks: "local-disk ~{disk_gb} SSD"
  }
}

## Join the shard results in the original order.
task MergeShards {
  input {
    Array[File] fasta_parts
    Array[File] table_parts
    File expected_lengths
    String docker_image
  }
  Int disk_gb = ceil(size(fasta_parts, "GB") * 2.2) + 20

  command <<<
    set -euo pipefail
    export LC_ALL=C

    cat ~{sep=" " fasta_parts} > oriented.fa

    first=1
    for t in ~{sep=" " table_parts}; do
      if [ "$first" -eq 1 ]; then cat "$t" > orientation.tsv; first=0
      else tail -n +2 "$t" >> orientation.tsv
      fi
    done

    # output must have the same names, order and lengths as the input
    awk '/^>/ { if (name != "") print name "\t" len; name = substr($1, 2); len = 0; next }
         { len += length($0) }
         END { if (name != "") print name "\t" len }' oriented.fa > output_lengths.tsv
    if ! cmp -s "~{expected_lengths}" output_lengths.tsv; then
      echo "ERROR: merged output differs from the input assembly (names, order or lengths)" >&2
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
  }

  runtime {
    docker: docker_image
    cpu: 2
    memory: "4 GB"
    disks: "local-disk ~{disk_gb} SSD"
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

## Per sequence: decide, reverse-complement if the minus strand wins, check, write.
## All sequences are aligned in one minimap2 call, so the index is loaded once.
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

    # PAF -> per aligned sequence: name, best_ref, plus, minus, orientation, flag
    decide() {
      awk -F'\t' -v mq=~{min_mapq} -v mb=~{min_block} -v mf=~{mixed_frac} '
        NF >= 12 && $12 + 0 >= mq && $11 + 0 >= mb { m[$1 SUBSEP $6 SUBSEP $5] += $10; tot[$1 SUBSEP $6] += $10 }
        END {
          for (k in tot) {
            split(k, a, SUBSEP); q = a[1]; r = a[2]
            if (!(q in best) || tot[k] > top[q] || (tot[k] == top[q] && r < best[q])) { best[q] = r; top[q] = tot[k] }
          }
          for (q in best) {
            p = m[q SUBSEP best[q] SUBSEP "+"] + 0; n = m[q SUBSEP best[q] SUBSEP "-"] + 0
            lo = (p < n) ? p : n
            printf "%s\t%s\t%.0f\t%.0f\t%s\t%s\n", q, best[q], p, n, (n > p ? "-" : "+"), \
                   ((p + n > 0 && lo / (p + n) > mf) ? "mixed" : "ok")
          }
        }' "$1"
    }

    # align everything in one call (index loaded once; threads work on different sequences)
    gzip -cdf "~{fasta}" | minimap2 -x ~{preset} -t ~{threads} ~{minimap2_args} "~{ref_index}" - > all.paf
    decide all.paf > decisions.tsv

    FROM='ACGTRYKMBDHVacgtrykmbdhv'
    TO='TGCAYRMKVHDBtgcayrmkvhdb'      # S, W, N are their own complement

    printf 'seq\tlength\tbest_ref\tplus_matches\tminus_matches\torientation\tflag\taction\tcheck\n' > rows.tsv
    : > oriented.fa
    : > flipped_all.fa
    : > input_lengths.tsv

    # one sequence after another
    for f in seqs/*.fa; do
      name=$(head -n 1 "$f" | awk '{ print substr($1, 2) }')
      len=$(awk 'NR > 1 { n += length($0) } END { print n + 0 }' "$f")
      printf '%s\t%s\n' "$name" "$len" >> input_lengths.tsv

      if [ "$len" -lt ~{min_block} ]; then
        res=$(printf '.\t0\t0\t.\ttoo_short')       # too short to align
      else
        res=$(awk -F'\t' -v q="$name" '$1 == q { print substr($0, length(q) + 2); found = 1; exit }
                                       END { if (!found) print ".\t0\t0\t.\tunaligned" }' decisions.tsv)
      fi
      IFS=$'\t' read -r best plus minus orient flag <<< "$res"

      action=KEPT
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
        cat flipped.fa >> flipped_all.fa
      else
        cat "$f" >> oriented.fa
        # ensure a trailing newline
        if [ -n "$(tail -c 1 "$f")" ]; then printf '\n' >> oriented.fa; fi
      fi

      printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tNA\n' \
        "$name" "$len" "$best" "$plus" "$minus" "$orient" "$flag" "$action" >> rows.tsv
    done

    # re-align all flipped sequences once: they should now be on the + strand
    : > checks.tsv
    if [ "~{validate}" = "true" ] && [ -s flipped_all.fa ]; then
      minimap2 -x ~{preset} -t ~{threads} "~{ref_index}" flipped_all.fa > check.paf
      decide check.paf > checks.tsv
    fi
    awk -F'\t' -v OFS='\t' -v validate=~{validate} '
      FILENAME == ARGV[1] { o[$1] = $5; next }
      FNR == 1 { print; next }
      $8 == "REVERSE_COMPLEMENTED" && validate == "true" { $9 = ($1 in o) ? (o[$1] == "+" ? "OK" : "FAIL") : "UNCONFIRMED" }
      { print }' checks.tsv rows.tsv > orientation.tsv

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
