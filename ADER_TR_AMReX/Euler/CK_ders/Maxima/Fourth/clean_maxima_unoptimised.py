#!/usr/bin/env python3
import re
import argparse
import sys

def simplify_file(input_path: str, output_path: str):
    # Read entire file into a single string
    with open(input_path, 'r') as f:
        content = f.read()

    # 1) Collapse line continuations: remove '&' used as continuation marker
    #    by joining lines directly where '&' appears before newline
    #    This avoids introducing spaces inside constructs like var**p
    content = re.sub(r"\s*&\s*\n\s*", "", content)

    # 2) Remove any remaining '&' characters (if stray) and collapse newlines to spaces
    content = content.replace('&', '')
    content = content.replace('\n', ' ')

    # 3) Replace quoted "uk" with uk
    content = content.replace('"uk"', 'uk')

    # 4) Detect var**p patterns and collect unique powers
    power_pat = re.compile(r"\b([A-Za-z_]\w*)\*\*([0-9]+)\b")
    powers = {}
    for var, exp in power_pat.findall(content):
        key = (var, exp)
        if key not in powers:
            powers[key] = f"{var}_pow{exp}"

    # 5) Prepend initialization of each unique power
    init_lines = [f"double {v_pow} = pow({var}, {exp});"
                  for (var, exp), v_pow in sorted(powers.items())]
    init_block = ''
    if init_lines:
        init_block = '\n'.join(init_lines) + '\n\n'

    # 6) Replace all var**p with var_powp in content
    def repl(m):
        return powers[(m.group(1), m.group(2))]
    content = power_pat.sub(repl, content)

    # 7) Write output: initialization block + single-line transformed content
    with open(output_path, 'w') as fout:
        fout.write(init_block)
        fout.write(content.strip() + '\n')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Simplify expressions: collapse continuations, replace "uk", and lift powers.')
    parser.add_argument('input', help='Path to input file')
    parser.add_argument('output', help='Path to output file')
    args = parser.parse_args()
    try:
        simplify_file(args.input, args.output)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)
