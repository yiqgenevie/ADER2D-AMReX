#!/usr/bin/env python3
import re
import sys

def clean_maxima_output(input_file, output_file):
    # Read and sanitize the entire Maxima output
    text = open(input_file, 'r').read()
    # Remove continuations and newlines
    text = text.replace('&', '').replace('\n', '')
    # Strip HTML/MathML tags
    text = re.sub(r'<[^>]*>', '', text)
    # Remove '&&' markers and all quotes
    text = text.replace('&&', '')
    text = re.sub(r'["\']', '', text)
    # Convert exponentiation to pow()
    text = re.sub(r'([A-Za-z0-9_]+)\*\*([0-9]+)', r'pow(\1,\2)', text)

    # Extract output variable names list: [name1,name2,...]:
    m_out = re.match(r"\s*\[([^\]]+)\]\s*:(.*)", text)
    if not m_out:
        sys.stderr.write(f"Error: could not parse output names from:\n{text[:200]}...\n")
        sys.exit(1)
    output_vars = [v.strip() for v in m_out.group(1).split(',') if v.strip()]
    rest = m_out.group(2)

    # Locate and extract balanced block(...) content
    start = rest.find('block(')
    if start < 0:
        sys.stderr.write("Error: 'block(' not found\n")
        sys.exit(1)
    idx = start + len('block(')
    depth = 1
    while idx < len(rest) and depth > 0:
        if rest[idx] == '(' or rest[idx] == '[':
            depth += 1
        elif rest[idx] == ')' or rest[idx] == ']':
            depth -= 1
        idx += 1
    if depth != 0:
        sys.stderr.write("Error: unmatched parentheses in block()\n")
        sys.exit(1)
    block_content = rest[start + len('block('): idx-1]

    # Split block_content into id-list and body
    # Find matching ']' for the initial id-list
    if not block_content.startswith('['):
        sys.stderr.write("Error: block content does not start with '['\n")
        sys.exit(1)
    d = 1
    j = 1
    while j < len(block_content) and d > 0:
        if block_content[j] == '[':
            d += 1
        elif block_content[j] == ']':
            d -= 1
        j += 1
    if d != 0:
        sys.stderr.write("Error: unmatched '[' in id-list\n")
        sys.exit(1)
    ids_list = block_content[1:j-1]
    ids = [v.strip() for v in ids_list.split(',') if v.strip()]
    body = block_content[j:]
    if body.startswith(','):
        body = body[1:]

    # Split body at top-level commas into term definitions and expression list
    parts = []
    cur = ''
    depth = 0
    for c in body:
        if c == ',' and depth == 0:
            parts.append(cur)
            cur = ''
        else:
            if c in '([[':
                depth += 1
            elif c in ')]':
                depth -= 1
            cur += c
    if cur:
        parts.append(cur)

    # First len(ids) are term definitions, next is the expressions list
    if len(parts) < len(ids) + 1:
        sys.stderr.write("Error: unexpected number of parts after splitting block body\n")
        sys.exit(1)
    term_defs = parts[:len(ids)]
    expr_list_str = parts[len(ids)].strip()
    if not expr_list_str.startswith('[') or not expr_list_str.endswith(']'):
        sys.stderr.write("Error: main expression list not found\n")
        sys.exit(1)
    inner = expr_list_str[1:-1]

    # Split inner into individual expressions respecting nested parentheses/brackets
    exprs = []
    cur = ''
    depth = 0
    for c in inner:
        if c == ',' and depth == 0:
            exprs.append(cur)
            cur = ''
        else:
            if c in '([':
                depth += 1
            elif c in ')]':
                depth -= 1
            cur += c
    if cur:
        exprs.append(cur)

    # Build C++ declarations for term placeholders
    decls = []
    for d in term_defs:
        lhs, rhs = d.split(':', 1)
        idx = lhs.strip().lstrip('%')
        expr = rhs.strip()
        for i in range(1, len(ids)+1):
            expr = re.sub(rf'%{i}\b', f'term{i}', expr)
        decls.append(f"double term{idx} = {expr};")

    # Map cleaned expressions to output variable names
    out_lines = decls + ['']
    for name, ex in zip(output_vars, exprs):
        e = ex.strip()
        for i in range(1, len(ids)+1):
            e = re.sub(rf'%{i}\b', f'term{i}', e)
        out_lines.append(f"double {name} = {e};")

    # Write cleaned output
    with open(output_file, 'w') as f:
        f.write("\n".join(out_lines))

if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.stderr.write(f"Usage: {sys.argv[0]} <input_file> <output_file>\n")
        sys.exit(1)
    clean_maxima_output(sys.argv[1], sys.argv[2])
