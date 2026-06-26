#!/usr/bin/env python3
"""Generate all files for mini-power-grid-control."""
import os

BASE = os.path.dirname(os.path.abspath(__file__))

def w(relpath, content):
    full = os.path.join(BASE, relpath)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "w", encoding="utf-8") as fh:
        fh.write(content)
    lines = content.count("\n")
    print(f"  {relpath}: {lines} lines")
    return lines

total = 0
