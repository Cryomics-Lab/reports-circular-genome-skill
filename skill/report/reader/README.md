# Offline read explorer

The report embeds the reference sequence and regional alignments for each junction. Input coordinates are zero-based, half-open. The viewer labels coordinates starting at one. The two mates of a fragment share a row label, with one read above the other. A dashed line points from a visible read toward its offscreen mate.

Use the identical reference sequence and coordinate origin for the FASTA, alignments and junction manifest. The extractor compares each displayed FASTA record against the reference supplied to the aligner. Decoy records can remain in the mapping reference.

Run inside the tools container:

    python3 extract.py config.json primary-pairs.sam.gz long-reads.sam.gz packet.json --mapping-fasta aligned-to.fa --highlight original-read-names.json

For a circular origin card, supply a second SAM pair aligned to the rotated chromosome and the same decoys. For example, append the following options if the mapping reference starts at original base 50,001:

    --origin-rotation 50000 --origin-mapping-fasta rotated.fa --origin-short-sam rotated-pairs.sam.gz --origin-long-sam rotated-long.sam.gz

The extractor checks the rotated sequence and decoys. The origin card includes alignments within 1,200 bp of either interval boundary and converts displayed positions back to the published chromosome coordinates. Reads that cross base 1 retain their continuous alignments.

The short-read input must be name-grouped and include both mates. When extracting a region from a BAM, retrieve the mate even if it lies outside the region, deduplicate records, then collate by query name. This viewer displays primary pairs on the same target. Pairs on different references, unmapped mates and secondary alignments are outside its counts. Regional counts cover fragments with at least one mate overlapping a 300 bp window to either side of a declared boundary. The optional highlights map junction IDs to read names from the original evidence ledger. Each join card includes every eligible primary pair and regional long read. The viewer draws the visible rows as the user scrolls. The original evidence pairs and discordant pairs appear first. Retain the original BAM or SAM for reanalysis.

Set reader_packet in the generator config to the packet path. The generator embeds the explorer in the HTML so the recipient can open it offline. A hash mismatch between packet and report FASTA stops rendering.

To add alternate sites for displayed short-read mates, run `python3 add_mate_hits.py packet.json mapping.fa rotated-mapping.fa output.json --mapper /path/to/minimap2` with the original mapper version. The helper re-aligns the original mate sequences as pairs against the checksum-verified references with the short-read preset, secondary reporting enabled and `-N 5`. Only entries whose original placement (reference, start, strand and CIGAR) is reproduced receive alternate-site data. Each stored alternate has its own alignment score, reference, strand and CIGAR. The full-color primary is the original paired choice; another individual mate placement may tie or exceed its score. Faded hits do not contribute to depth, consensus or evidence counts.
