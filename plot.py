"""Generate the README plot from results.csv using the standard library."""
import csv
from pathlib import Path

with open('results.csv', newline='') as f:
    rows = list(csv.reader(f))[1:]
values = [(a[0],float(a[1]),float(a[2])) for a in rows]
scale, decimals = 2800, 4
svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 820 390" font-family="sans-serif" fill="#17314a">',
       '<rect width="820" height="390" fill="#f4f7fb" rx="14"/>',
       '<text x="30" y="40" font-size="22" font-weight="bold">Mean trace distance · lower is better</text>',
       '<text x="30" y="78" font-size="14">Shots per basis</text>',
       '<text x="217" y="78" fill="#536c96">Uncorrected</text>',
       '<text x="410" y="78" fill="#00776b">Calibrated</text>']
for i,(label,a,b) in enumerate(values):
    y = 103 + i*71
    svg.append(f'<text x="30" y="{y+25}">{label}</text>')
    for j,(v,c) in enumerate([(a,'#536c96'),(b,'#00776b')]):
        x = 210 + v*scale
        svg.append(f'<rect x="210" y="{y+j*23}" width="{v*scale}" height="18" rx="3" fill="{c}"/>')
        svg.append(f'<text x="{x+9}" y="{y+15+j*23}">{v:.{decimals}f}</text>')
Path('comparison.svg').write_text(''.join(svg)+'</svg>',encoding='utf8')
