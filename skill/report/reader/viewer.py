"""Embed the offline viewer in the assembly report when its packet is available."""
import hashlib
import json
from pathlib import Path


def render_viewer(cfg):
    if not cfg.get("reader_packet"):
        return ""
    packet = json.loads(Path(cfg["reader_packet"]).read_text())
    if hashlib.sha256(Path(cfg["fasta"]).read_bytes()).hexdigest() != packet["sha256"]:
        raise ValueError("Reader packet and report FASTA hashes differ")
    template = Path(__file__).with_name("viewer.html").read_text()
    return template.replace("__PACKET__", json.dumps(packet,separators=(",",":")).replace("<",r"\u003c"))
