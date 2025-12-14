#!/usr/bin/env python3
import re
import sys

def split_top_level(s):
    """Split s on commas that are not nested inside (), [], or {}."""
    parts, cur, depth = [], '', 0
    for c in s:
        if c in '([{':
            depth += 1; cur += c
        elif c in ')]}':
            depth -= 1; cur += c
        elif c == ',' and depth == 0:
            parts.append(cur.strip()); cur = ''
        else:
            cur += c
    if cur.strip():
        parts.append(cur.strip())
    return parts

def clean_maxima_output(input_file, output_file):
    raw = open(input_file).read()

    # 1) Strip ALL HTML tags
    text = re.sub(r'<[^>]+>', '', raw)

    # 2) Remove all '&', collapse &&, newlines, multi‑spaces
    text = text.replace('&', '')
    text = text.replace('&&', '').replace('\n', ' ')
    text = re.sub(r'\s+', ' ', text).strip()

    # 3) Fix broken‑by‑spaces pieces
    text = re.sub(r'%\s+(\d+)', r'%\1', text)
    text = re.sub(r'u\s+(\d+)', r'u\1', text)
    text = re.sub(r'(\d(?:\.\d+)?)\s+E([+\-]?\d+)', r'\1E\2', text)
    text = re.sub(r'Gamm\s*a', 'Gamma', text)

    # 4) Strip quotes
    text = text.replace('"', '').replace("'", "")

    # 5) Normalize '**' (remove spaces around it), then convert ANY identifier**N → pow(id,N)
    text = re.sub(r'\s*\*\*\s*', '**', text)
    text = re.sub(
        r'\b([A-Za-z_]\w*)\*\*([0-9]+)\b',
        r'pow(\1,\2)',
        text
    )

    # 6) Extract [name1,...] := block(...)
    m = re.search(r'\[\s*([^\]]*?)\s*\]\s*[:=]\s*block', text)
    if not m:
        sys.stderr.write("Error: name list not found before block(...)\n")
        sys.exit(1)
    names = [n.strip() for n in m.group(1).split(',') if n.strip()]

    # 7) Locate and extract block(...) interior
    start = text.find('block(')
    if start < 0:
        sys.stderr.write("Error: couldn't find block(\n"); sys.exit(1)
    idx = text.find('(', start) + 1
    depth = 1
    while idx < len(text) and depth > 0:
        if text[idx] == '(': depth += 1
        elif text[idx] == ')': depth -= 1
        idx += 1
    if depth != 0:
        sys.stderr.write("Error: unbalanced parentheses in block(...)\n"); sys.exit(1)
    body = text[text.find('(', start)+1 : idx-1]

    # 8) Split into args: [CSE], defs…, [outputs]
    args = split_top_level(body)
    if len(args) < 3:
        sys.stderr.write("Error: unexpected number of arguments in block(...)\n"); sys.exit(1)
    defs    = args[1:-1]
    outputs = args[-1].strip()
    if not (outputs.startswith('[') and outputs.endswith(']')):
        sys.stderr.write("Error: final argument is not a [...] list\n"); sys.exit(1)
    exprs = split_top_level(outputs[1:-1])

    # 9) Build term declarations
    decls = []
    for d in defs:
        if ':' not in d:
            continue
        lhs, rhs = d.split(':', 1)
        idx_num = lhs.strip().lstrip('%')
        rhs_clean = re.sub(r'%(\d+)\b', lambda m: f'term{m.group(1)}', rhs.strip())
        decls.append(f'double term{idx_num} = {rhs_clean};')

    # 10) Build final assignments
    assigns = []
    for name, ex in zip(names, exprs):
        expr_clean = re.sub(r'%(\d+)\b', lambda m: f'term{m.group(1)}', ex.strip())
        assigns.append(f'{name} = {expr_clean};')

    # 11) Post‑clean each line:
    cleaned = []
    for ln in decls + [''] + assigns:
        # a) merge any spaces between digits in "term…"
        def _merge(m):
            digits = re.findall(r'\d+', m.group(1))
            return 'term' + ''.join(digits)
        ln = re.sub(r'term((?:\s*\d)+)', _merge, ln)

        # b) remove spaces around *, +, -, /
        ln = re.sub(r'\s*([*+\-/])\s*', r'\1', ln)

        # c) normalize '**' again and convert any leftover ** into pow(...)
        ln = re.sub(r'\s*\*\*\s*', '**', ln)
        ln = re.sub(
            r'\b([A-Za-z_]\w*)\*\*([0-9]+)\b',
            r'pow(\1,\2)',
            ln
        )

        cleaned.append(ln)

    # 12) Write out
    with open(output_file, 'w') as f:
        f.write('\n'.join(cleaned))


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.stderr.write(f"Usage: {sys.argv[0]} <input_maxima.txt> <output_cpp.txt>\n")
        sys.exit(1)
    clean_maxima_output(sys.argv[1], sys.argv[2])
