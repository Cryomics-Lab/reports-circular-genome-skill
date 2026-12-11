"""Request a constrained decision from a local llama.cpp server, recording the inputs."""
import argparse
import json
import time
import urllib.request
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("skill", type=Path)
parser.add_argument("packet", type=Path)
parser.add_argument("result", type=Path)
args = parser.parse_args()
messages = [
    {"role": "system", "content": args.skill.read_text()},
    {"role": "user", "content": args.packet.read_text()},
]
request = {"messages": messages, "temperature": 0, "seed": 183, "max_tokens": 750,
           "chat_template_kwargs": {"enable_thinking": False}}
start = time.monotonic()
with urllib.request.urlopen(urllib.request.Request(
    "http://127.0.0.1:8080/v1/chat/completions", data=json.dumps(request).encode(),
    headers={"Content-Type": "application/json"}), timeout=600) as response:
    answer = json.load(response)
args.result.write_text(json.dumps({"seconds": time.monotonic() - start, "request": request,
                                   "answer": answer}, indent=2))
print(answer["choices"][0]["message"].get("content"))
