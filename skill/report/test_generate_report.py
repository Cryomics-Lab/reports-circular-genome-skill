#!/usr/bin/env python3
"""Unit tests for generate_report.py covering mixed multi-replicon FASTA records
and strict honest-closure validation (SCORING.md Section D)."""
import os
import tempfile
import unittest
from pathlib import Path

import generate_report as gr


class TestCircularReport(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.d = Path(self.tmp.name)
        self.multi_fa = self.d / "mixed.fna"
        self.multi_fa.write_text(
            ">chr1_verified\n" + "ACGT" * 500 + "\n"
            ">chr2_candidate\n" + "GGCC" * 400 + "\n"
            ">plasmid_linear\n" + "AACC" * 200 + "\n"
            ">frag_ctg\n" + "TTGG" * 150 + "\n"
            ">unassessed_ctg\n" + "CGTA" * 100 + "\n"
        )
        self.single_fa = self.d / "single.fna"
        self.single_fa.write_text(">only_chr\n" + "ACGT" * 500 + "\n")

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_mixed_multi_replicon_report(self) -> None:
        out_html = str(self.d / "mixed.html")
        cfg = {
            "title": "Mixed Multi-Replicon Test",
            "dataset_type": "multi-genome",
            "fasta": str(self.multi_fa),
            "replicons": {
                "chr1_verified": {
                    "topology": "circular",
                    "full_cycle_attested": True,
                    "expected_joins": 2,
                    "origin_wrap_verified": True,
                    "start_gene": "dnaA",
                },
                "chr2_candidate": {
                    "topology": "circular",
                    "full_cycle_attested": True,
                    "expected_joins": 2,
                    "origin_wrap_verified": True,
                },
                "plasmid_linear": {"topology": "linear"},
                "frag_ctg": {"topology": "fragmented"},
                "unassessed_ctg": {"topology": "unassessed"},
            },
            "junctions": [
                {"replicon": "chr1_verified", "name": "J1", "start": 100, "end": 120, "status": "verified"},
                {"replicon": "chr1_verified", "name": "J2", "start": 800, "end": 850, "status": "verified"},
                {"replicon": "chr1_verified", "name": "J_rej", "start": 400, "end": 410, "status": "rejected"},
                {"replicon": "chr2_candidate", "name": "C1", "start": 100, "end": 150, "status": "verified"},
                {"replicon": "chr2_candidate", "name": "C2", "start": 500, "end": 550, "status": "unverified"},
                {"replicon": "plasmid_linear", "name": "L1", "start": 50, "end": 80, "status": "verified"},
                {"replicon": "frag_ctg", "name": "F1", "start": 20, "end": 40, "status": "graph_only"},
            ],
        }
        gr.build_html(cfg, out_html)
        text = Path(out_html).read_text()
        self.assertIn("1/5 verified closed circular", text)
        self.assertIn("Verified closed circular replicon (2/2 joins + origin wrap verified)", text)
        self.assertIn("Candidate circle (1 verified, 1 non-verified", text)
        self.assertIn("Linear replicon (1 verified, 0 non-verified join(s))", text)
        self.assertIn("Fragmented / incomplete assembly", text)
        self.assertIn("Topology unassessed — no cycle joins recorded", text)

    def test_unknown_replicon_fails(self) -> None:
        cfg = {
            "fasta": str(self.single_fa),
            "junctions": [{"replicon": "does_not_exist", "name": "J1", "start": 10, "end": 20, "status": "verified"}],
        }
        with self.assertRaises(ValueError):
            gr.build_html(cfg, str(self.d / "fail1.html"))

    def test_missing_replicon_on_multi_fasta_fails(self) -> None:
        cfg = {
            "fasta": str(self.multi_fa),
            "junctions": [{"name": "J1", "start": 10, "end": 20, "status": "verified"}],
        }
        with self.assertRaises(ValueError):
            gr.build_html(cfg, str(self.d / "fail2.html"))

    def test_arbitrary_status_rejected(self) -> None:
        cfg = {
            "fasta": str(self.single_fa),
            "junctions": [{"replicon": "only_chr", "name": "J1", "start": 10, "end": 20, "status": "probably_fine"}],
        }
        with self.assertRaises(ValueError):
            gr.build_html(cfg, str(self.d / "fail3.html"))

    def test_single_verified_join_cannot_promote_without_full_cycle_attestation(self) -> None:
        out_html = str(self.d / "no_attest.html")
        cfg = {
            "fasta": str(self.single_fa),
            "replicons": {"only_chr": {"topology": "circular"}},
            "junctions": [{"replicon": "only_chr", "name": "J1", "start": 10, "end": 20, "status": "verified"}],
        }
        gr.build_html(cfg, out_html)
        text = Path(out_html).read_text()
        self.assertNotIn("Verified closed circular replicon", text)
        self.assertIn("full-cycle attestation missing", text)

    def test_only_rejected_join_never_promotes_to_closed(self) -> None:
        out_html = str(self.d / "rej_only.html")
        cfg = {
            "fasta": str(self.single_fa),
            "replicons": {
                "only_chr": {
                    "topology": "circular",
                    "full_cycle_attested": True,
                    "expected_joins": 1,
                    "origin_wrap_verified": True,
                }
            },
            "junctions": [{"replicon": "only_chr", "name": "J1", "start": 10, "end": 20, "status": "rejected"}],
        }
        gr.build_html(cfg, out_html)
        text = Path(out_html).read_text()
        self.assertNotIn("Verified closed circular replicon", text)
        self.assertIn("Topology unassessed — no cycle joins recorded", text)

    def test_missing_and_zero_depth_are_distinct(self) -> None:
        cfg = {"fasta": str(self.single_fa)}
        out = self.d / "depth.html"
        gr.build_html(cfg, str(out))
        self.assertIn("median unavailable", out.read_text())
        cfg["median_depth"] = 0
        gr.build_html(cfg, str(out))
        self.assertIn("median = 0.0x", out.read_text())

    def test_no_fake_flat_measured_depth_trace_when_only_median_given(self) -> None:
        out_html = str(self.d / "median_only.html")
        cfg = {
            "fasta": str(self.single_fa),
            "median_depth": 42.0,
            "replicons": {"only_chr": {"topology": "circular"}},
            "junctions": [
                {"replicon": "only_chr", "name": "J1", "start": 500, "end": 550, "status": "verified", "av_rel_dp": 1.02}
            ],
        }
        gr.build_html(cfg, out_html)
        text = Path(out_html).read_text()
        self.assertIn("No windowed depth trace provided", text)
        # Depth polyline uses stroke="#2563eb"; must NOT be fabricated without windowed bins
        self.assertNotIn('stroke="#2563eb" stroke-width="1.6"', text)

    def test_non_bool_attestation_strings_rejected(self) -> None:
        for field in ("full_cycle_attested", "origin_wrap_verified"):
            cfg = {
                "fasta": str(self.single_fa),
                "replicons": {"only_chr": {"topology": "circular", field: "false", "expected_joins": 1}},
                "junctions": [{"replicon": "only_chr", "name": "J1", "start": 10, "end": 20, "status": "verified"}],
            }
            with self.assertRaises(ValueError):
                gr.build_html(cfg, str(self.d / f"bad_bool_{field}.html"))

    def test_duplicate_cycle_join_id_rejected(self) -> None:
        cfg = {
            "fasta": str(self.single_fa),
            "replicons": {
                "only_chr": {
                    "topology": "circular",
                    "full_cycle_attested": True,
                    "expected_joins": 2,
                    "origin_wrap_verified": True,
                }
            },
            "junctions": [
                {"replicon": "only_chr", "name": "J1", "start": 10, "end": 20, "status": "verified"},
                {"replicon": "only_chr", "name": "J1", "start": 500, "end": 520, "status": "verified"},
            ],
        }
        with self.assertRaises(ValueError):
            gr.build_html(cfg, str(self.d / "dup_join.html"))

    def test_per_replicon_depth_anomalies_and_verification_isolation(self) -> None:
        depth_tsv = self.d / "depth.tsv"
        depth_tsv.write_text(
            "replicon\tstart\tend\tmean_dp\tmin_dp\tmax_dp\n"
            "chr1_verified\t0\t1000\t50.0\t45\t55\n"
            "chr1_verified\t1000\t2000\t50.0\t45\t55\n"
            "chr2_candidate\t0\t800\t10.0\t8\t12\n"
            "chr2_candidate\t800\t1600\t10.0\t8\t12\n"
        )
        anom_tsv = self.d / "anom.tsv"
        anom_tsv.write_text(
            "replicon\tstart\tend\trel_dp\tmin_dp\n"
            "chr2_candidate\t400\t500\t2.10\t20\n"
        )
        ver_tsv = self.d / "ver.tsv"
        ver_tsv.write_text(
            "replicon\tjunction\thifi_span_full\thifi_span_left\thifi_span_right\thifi_clip_1kb\tav_min_dp\tav_mean_dp\tav_rel_dp\n"
            "chr1_verified\tJ1\t9\t10\t11\t0\t48\t50.0\t1.00\n"
            "chr2_candidate\tJ1\t0\t2\t2\t5\t7\t10.0\t0.95\n"
        )
        out_html = str(self.d / "isolated.html")
        cfg = {
            "fasta": str(self.multi_fa),
            "depth_tsv": str(depth_tsv),
            "depth_anomalies_tsv": str(anom_tsv),
            "verification_tsv": str(ver_tsv),
            "replicons": {
                "chr1_verified": {"topology": "circular", "full_cycle_attested": True, "expected_joins": 1, "origin_wrap_verified": True},
                "chr2_candidate": {"topology": "circular", "full_cycle_attested": True, "expected_joins": 1, "origin_wrap_verified": True},
                "plasmid_linear": {"topology": "linear"},
                "frag_ctg": {"topology": "fragmented"},
                "unassessed_ctg": {"topology": "unassessed"},
            },
            "junctions": [
                {"replicon": "chr1_verified", "name": "J1", "start": 100, "end": 120, "status": "verified"},
                {"replicon": "chr2_candidate", "name": "J1", "start": 200, "end": 220, "status": "unverified"},
            ],
        }
        gr.build_html(cfg, out_html)
        text = Path(out_html).read_text()
        # Same junction name J1 on different replicons gets distinct anchors and distinct verification metrics
        self.assertIn('id="j-chr1_verified-J1"', text)
        self.assertIn('id="j-chr2_candidate-J1"', text)
        self.assertIn("9 / 10 / 11", text)
        self.assertIn("0 / 2 / 2", text)
        # Anomaly appears on chr2_candidate only, not chr1_verified
        chr1_sec = text.split('Read Depth &amp; GC Profile — <code>chr1_verified</code>')[1].split('Read Depth &amp; GC Profile — <code>chr2_candidate</code>')[0]
        chr2_sec = text.split('Read Depth &amp; GC Profile — <code>chr2_candidate</code>')[1].split('Read Depth &amp; GC Profile — <code>plasmid_linear</code>')[0]
        self.assertNotIn("Flagged window 400", chr1_sec)
        self.assertIn("Flagged window 400", chr2_sec)
        self.assertIn("median = 50.0x", chr1_sec)
        self.assertIn("median = 10.0x", chr2_sec)
        # Check human-friendly executive summary, circular overview, jump links, and collapsed tech details
        self.assertIn("Executive Summary", text)
        self.assertIn("Genome Overview Map", text)
        self.assertIn('href="#j-chr1_verified-J1"', text)
        self.assertIn("<details class=\"tech-details\">", text)

    def test_ambiguous_multi_fasta_tsvs_rejected(self) -> None:
        bad_depth = self.d / "bad_depth.tsv"
        bad_depth.write_text("start\tend\tmean_dp\n0\t1000\t50.0\n")
        with self.assertRaises(ValueError):
            gr.build_html({"fasta": str(self.multi_fa), "depth_tsv": str(bad_depth)}, str(self.d / "amb1.html"))

        bad_anom = self.d / "bad_anom.tsv"
        bad_anom.write_text("start\tend\trel_dp\n0\t1000\t2.0\n")
        with self.assertRaises(ValueError):
            gr.build_html({"fasta": str(self.multi_fa), "depth_anomalies_tsv": str(bad_anom)}, str(self.d / "amb2.html"))

        bad_ver = self.d / "bad_ver.tsv"
        bad_ver.write_text("junction\thifi_span_full\nJ1\t5\n")
        with self.assertRaises(ValueError):
            gr.build_html(
                {
                    "fasta": str(self.multi_fa),
                    "verification_tsv": str(bad_ver),
                    "junctions": [{"replicon": "chr1_verified", "name": "J1", "start": 10, "end": 20, "status": "verified"}],
                },
                str(self.d / "amb3.html"),
            )

    def test_dual_depth_tracks_and_automatic_oob_flagging(self) -> None:
        all_dp = self.d / "all_dp.tsv"
        all_dp.write_text(
            "replicon\tstart\tend\tmean_dp\tmin_dp\tmax_dp\n"
            "only_chr\t0\t1000\t100.0\t90\t110\n"
            "only_chr\t1000\t2000\t100.0\t95\t105\n"
        )
        uniq_dp = self.d / "uniq_dp.tsv"
        uniq_dp.write_text(
            "replicon\tstart\tend\tmean_dp\tmin_dp\tmax_dp\n"
            "only_chr\t0\t1000\t100.0\t90\t110\n"
            "only_chr\t1000\t2000\t5.0\t0\t12\n"
        )
        out_html = str(self.d / "dual.html")
        gr.build_html(
            {
                "fasta": str(self.single_fa),
                "depth_tsv": str(all_dp),
                "depth_unique_tsv": str(uniq_dp),
                "replicons": {"only_chr": {"topology": "circular"}},
                "junctions": [{"replicon": "only_chr", "name": "J1", "start": 100, "end": 120, "status": "verified"}],
            },
            out_html,
        )
        text = Path(out_html).read_text()
        self.assertIn("MAPQ-dependent dip", text)
        self.assertIn("Uniquely mapped (MAPQ≥20): 1 windows ≤0.45x", text)
        self.assertIn("Primary track: 2 windows, 0 outside 0.45x–1.55x", text)

    def test_bandage_svg_and_inline_viewer_mounts(self) -> None:
        raw_svg = self.d / "raw-bandage.svg"
        raw_svg.write_text('<?xml version="1.0"?><svg viewBox="0 0 100 50"><circle cx="25" cy="25" r="10"/></svg>')
        phased_svg = self.d / "phased-bandage.svg"
        phased_svg.write_text('<svg viewBox="0 0 100 50"><rect x="10" y="10" width="80" height="30"/></svg>')
        out_html = str(self.d / "bandage.html")
        gr.build_html(
            {
                "fasta": str(self.single_fa),
                "bandage_raw_svg": str(raw_svg),
                "bandage_raw_caption": "Raw Bandage test caption",
                "bandage_phased_svg": str(phased_svg),
                "bandage_phased_caption": "Phased Bandage test caption",
                "replicons": {"only_chr": {"topology": "circular"}},
                "junctions": [{"replicon": "only_chr", "name": "J1", "start": 100, "end": 120, "status": "verified"}],
            },
            out_html,
        )
        text = Path(out_html).read_text()
        self.assertIn("Raw Bandage test caption", text)
        self.assertIn("Phased Bandage test caption", text)
        self.assertIn('<circle cx="25" cy="25" r="10"/>', text)
        self.assertIn('<rect x="10" y="10" width="80" height="30"/>', text)
        self.assertIn('data-bandage-zoom="1"', text)
        self.assertIn('data-bz="reset"', text)

    def test_per_join_bandage_crop_via_dir_and_captions_tsv(self) -> None:
        jg_dir = self.d / "join-graphs"
        jg_dir.mkdir()
        (jg_dir / "J1.svg").write_text('<svg viewBox="0 0 120 60"><line x1="0" y1="30" x2="120" y2="30"/></svg>')
        cap_tsv = jg_dir / "captions.tsv"
        cap_tsv.write_text("join\tsvg\tcaption\nJ1\tJ1.svg\tChosen path: u1R -> s52 -> u5R\n")
        out_html = str(self.d / "jg.html")
        gr.build_html(
            {
                "fasta": str(self.single_fa),
                "join_graphs_dir": str(jg_dir),
                "join_graphs_tsv": str(cap_tsv),
                "replicons": {"only_chr": {"topology": "circular"}},
                "junctions": [{"replicon": "only_chr", "name": "J1", "start": 100, "end": 120, "status": "verified"}],
            },
            out_html,
        )
        text = Path(out_html).read_text()
        self.assertIn("Chosen path: u1R -&gt; s52 -&gt; u5R", text)
        self.assertIn('<line x1="0" y1="30" x2="120" y2="30"/>', text)
        self.assertIn("bandage-fig-inline", text)


if __name__ == "__main__":
    unittest.main()
