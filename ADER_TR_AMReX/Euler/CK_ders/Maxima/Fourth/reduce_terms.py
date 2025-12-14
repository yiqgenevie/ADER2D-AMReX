#!/usr/bin/env python3
import re
import argparse
from collections import Counter


def reduce_terms(input_path: str, output_path: str, max_terms: int):
    # Read the entire file
    with open(input_path, 'r') as f:
        text = f.read()

    # 1) Extract all 'double termN = expr;' definitions
    def_pat = re.compile(r'^\s*double\s+(term\d+)\s*=\s*(.+?);\s*$', re.MULTILINE)
    definitions = {m.group(1): m.group(2).strip() for m in def_pat.finditer(text)}

    if not definitions:
        print("No term definitions found. Exiting.")
        return

    # 2) Count usage of each term throughout the entire document (including definitions)
    usage = Counter({
        name: len(re.findall(rf'\b{re.escape(name)}\b', text))
        for name in definitions
    })

    # 3) Determine which terms to keep based on highest usage
    keep = {term for term, _ in usage.most_common(max_terms)}
    inline_terms = {term: expr for term, expr in definitions.items() if term not in keep}

    # 4) Recursively expand dropped-term expressions
    if inline_terms:
        changed = True
        while changed:
            changed = False
            for name, expr in list(inline_terms.items()):
                def repl(m):
                    ref = m.group(1)
                    return f"({inline_terms[ref]})"
                pattern = re.compile(rf"\b({'|'.join(map(re.escape, inline_terms.keys()))})\b")
                new_expr = pattern.sub(repl, expr)
                if new_expr != expr:
                    inline_terms[name] = new_expr
                    changed = True

    # 5) Rewrite lines with inlining dropped terms
    lines = text.splitlines()
    rewritten = []
    for line in lines:
        m = def_pat.match(line)
        if m:
            name, expr = m.group(1), m.group(2)
            if name in keep:
                # inline dropped terms
                if inline_terms:
                    expr = re.sub(
                        rf"\b({'|'.join(map(re.escape, inline_terms.keys()))})\b",
                        lambda mo: f"({inline_terms[mo.group(1)]})",
                        expr
                    )
                rewritten.append(f"double {name} = {expr};")
            # else skip definition
        else:
            new_line = line
            if inline_terms:
                new_line = re.sub(
                    rf"\b({'|'.join(map(re.escape, inline_terms.keys()))})\b",
                    lambda mo: f"({inline_terms[mo.group(1)]})",
                    new_line
                )
            rewritten.append(new_line)

    # 6) Handle pow(base, exp) expressions: collect unique instances
    pow_pat = re.compile(r'pow\(\s*([A-Za-z_]\w*)\s*,\s*(\d+)\s*\)')
    pow_instances = set()
    for line in rewritten:
        for m in pow_pat.finditer(line):
            base, exp = m.group(1), m.group(2)
            pow_instances.add((base, exp))

    # 7) Generate pow variable definitions
    pow_defs = []
    for base, exp in sorted(pow_instances):
        var = f"{base}_pow{exp}"
        pow_defs.append(f"double {var} = pow({base}, {exp});")

    # 8) Replace pow calls with variables
    final = []
    for line in rewritten:
        new_line = line
        new_line = pow_pat.sub(lambda m: f"{m.group(1)}_pow{m.group(2)}", new_line)
        final.append(new_line)

    # 9) Combine output: insert pow_defs at top
    output_lines = []
    # place pow_defs before other code (after includes/directives)
    inserted = False
    for line in final:
        if not inserted and not line.strip().startswith('#') and line.strip():
            # insert pow definitions here
            output_lines.extend(pow_defs)
            inserted = True
        output_lines.append(line)
    if not inserted:
        output_lines = pow_defs + final

    # Write the cleaned file
    with open(output_path, 'w') as f:
        f.write("\n".join(output_lines))

    print(f"Kept {len(keep)} terms (of {len(definitions)}), generated {len(pow_defs)} pow variables; output: {output_path}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="Keep top-N term definitions, inline the rest, and hoist pow calls to variables."
    )
    parser.add_argument('input', help="Original C++ file (e.g., cleaned4th.txt)")
    parser.add_argument('output', help="Cleaned C++ file (e.g., reduced.cpp)")
    parser.add_argument('-n', '--max-terms', type=int, required=True,
                        help="Maximum number of term definitions to keep")
    args = parser.parse_args()
    reduce_terms(args.input, args.output, args.max_terms)
