"""Render the two-model benchmark from measured outputs. All plots are inline."""
import argparse
import html
import json
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("work", type=Path)
p.add_argument("output", type=Path)
args = p.parse_args()
def read(path):
    return json.loads((args.work / path).read_text())
def esc(value):
    return html.escape(str(value))
e = read("evidence/evidence.json")
parts = ["""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>Downsampled assembly and closure evidence</title>
<style>body{font:17px/1.5 system-ui,sans-serif;color:#172d39;background:#fafafa;max-width:900px;margin:3em auto;padding:0 1.2em}h1,h2{line-height:1.2}figure,article{background:white;border:1px solid #ccd6d8;padding:1em;margin:1em 0}svg{width:100%;height:auto}svg text{font:13px system-ui}th,td{text-align:left;padding:.35em .7em;border-bottom:1px solid #ccd6d8}blockquote{margin:0;white-space:pre-wrap}code{overflow-wrap:anywhere}</style>
<h1>Downsampled assembly and closure evidence</h1><p>One enriched microbial sample, assembled de novo on grid. Genome count and replicon topology remain undetermined. The assay below tests one candidate join.</p>
<h2>Assembly</h2><p>Hybrid SPAdes used 1,308,538 short-read pairs and 3,693 HiFi reads. Paired libraries were sampled together at 20%, and the long-read library at 80%. Enrichment preceded sampling. The benchmark therefore does not measure separation of a raw community.</p>"""]
parts.append(f"<p>The assembler emitted <b>{e['contigs']:,} contigs</b> totaling {e['total_bp']:,} bp. N50 across all emitted contigs was {e['n50_bp']:,} bp. {e['contigs_ge_1000']:,} contigs at least 1 kb long account for {e['total_ge_1000']:,} bp.</p>")
sizes = e["top_lengths"]
parts.append(f'<figure><svg viewBox="0 0 800 {len(sizes)*23+10}" role="img" aria-label="Longest contigs in descending order, length in base pairs">')
for i,n in enumerate(sizes):
    y=23*i+4
    w=555*n/sizes[0]
    parts.append(f'<text x="4" y="{y+13}">{i+1}</text><rect x="35" y="{y}" width="{w:.2f}" height="16" fill="#32636e"/><text x="{42+w:.1f}" y="{y+13}">{n:,} bp</text>')
parts.append('</svg><figcaption>Longest contigs, ranked by length. Each bar begins at zero.</figcaption></figure>')
tracks=e["local_tracks"]
parts.append(f"<h2>Do the ends of the longest contig meet?</h2><p><code>{esc(e['largest_id'])}</code> was selected by length before mapping. Rotating this candidate put its proposed end-to-start junction inside a mapping target. The other contigs remained in the reference. {e['junction_spanning_read_names']} distinct HiFi read names passed the spanning filter. The topology remains unresolved.</p>")
height=94+min(len(tracks),35)*11
parts.append(f'<figure><svg viewBox="0 0 800 {height}" role="img" aria-label="Long-read alignment tracks around the proposed join"><line x1="400" x2="400" y1="15" y2="{height-28}" stroke="#cc5636"/><text x="400" y="13" text-anchor="middle">proposed join</text>')
for i,(name,start,end,q,span) in enumerate(sorted(tracks, key=lambda t:t[1])[:35]):
    left=max(30,400+370*start/2000)
    right=min(770,400+370*end/2000)
    y=29+i*11
    parts.append(f'<line x1="{left}" x2="{right}" y1="{y}" y2="{y}" stroke="{"#146953" if span else "#627a92"}" stroke-width="4"><title>{esc(name)} · MAPQ {q}</title></line>')
parts.append(f'<text x="30" y="{height-6}">−2 kb</text><text x="770" y="{height-6}" text-anchor="end">+2 kb</text></svg><figcaption>{min(35,len(tracks))} of {len(tracks)} local alignments shown. Green spans require a primary alignment with MAPQ ≥20 and one contiguous aligned block reaching ≥100 bp onto both sides. Blue lines show other aligned intervals. Coverage at a flank can also arise from a fragment that continues into a different contig. No other end pairing was assayed.</figcaption></figure>')
comparison = args.work / "breadth.json"
if comparison.is_file():
    ref = json.loads(comparison.read_text())[0]
    parts.append(f"<h2>Full-data comparison</h2><p>After freezing the assembly, primary alignment intervals from the downsampled contigs covered {ref['interval_union_bp']:,} of {ref['length']:,} positions ({100*ref['interval_breadth']:.2f}%) on the full-data candidate. This measures interval breadth. It does not establish base accuracy, correct ordering or closure. Both assemblies derive from the same study.</p>")
parts.append("<h2>Model trials</h2><p>Both local models received the same skill, action menu and measured evidence. The harness supplied the assembler and alignment commands. This tests model decisions using a shared assembly.</p>")
for key,label in [("gemma","Gemma 4 26B-A4B"),("qwen","Qwen2.5 3B")]:
    parts.append(f"<h3>{label}</h3>")
    for file,title in [("plan-final","Assembly choice"),("review","Interpretation")]:
        d=read(f"{key}-{file}.json")
        a=d["answer"]
        u=a.get("usage",{})
        parts.append(f"<article><strong>{title}</strong><blockquote>{esc(a['choices'][0]['message']['content'])}</blockquote><small>{d['seconds']:.1f} s · {u.get('prompt_tokens','?')} input tokens · {u.get('completion_tokens','?')} output tokens</small></article>")
parts.append("<h2>Scope</h2><p>One sample and one trial per model. No external reference entered the assembly or model prompts. An unresolved join is consistent with limited spanning depth, alternative graph paths or a linear end. The trial does not establish the source genome count or evaluate every graph junction.</p></html>")
assessment = args.work / "assessment.txt"
if assessment.exists():
    parts.insert(-1, "<h2>Review of model answers</h2>" + "".join(
        f"<p>{esc(line)}</p>" for line in assessment.read_text().splitlines() if line))
args.output.write_text("\n".join(parts))
