#!/usr/bin/env python3
import os, sys
BASE = os.path.dirname(os.path.abspath(__file__))

def wf(rel, content):
    path = os.path.join(BASE, rel)
    with open(path, 'w') as f:
        f.write(content)
    print(f"Wrote {rel}: {content.count(chr(10))} lines")

# Write chunk files
