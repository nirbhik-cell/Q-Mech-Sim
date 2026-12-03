r"""Prepare the project website from the Markdown in this repository, for Jekyll to build.

This script turns the Markdown into pages in site/, which is a Jekyll source folder. Jekyll adds the
layout in docs/jekyll/ and writes the finished website to _site/. The GitHub Actions workflow in
.github/workflows/pages.yml runs both steps and publishes the result.

The site is a project page under the main site, at
https://nirbhik-cell.github.io/Q-Mech-Sim/. It loads the main site's stylesheet, fonts,
scripts and KaTeX from /assets/, so it shares its design and light/dark toggle.

Usage:
    pip install markdown pygments
    python docs/build_site.py
    cd site
    bundle install
    bundle exec jekyll build --destination ../_site

To look at the pages on your own computer, set ASSET_BASE=https://nirbhik-cell.github.io before
running the script, so the main site's files are loaded from the web.

Math written as $...$ and $$...$$ is converted to the \\( \\) and \\[ \\] delimiters that the main
site's math.js renders. Each figure has a light and a dark version, and the page shows the one that
matches the theme.
"""

from __future__ import annotations

import html
import json
import os
import re
import shutil
import sys
from dataclasses import dataclass
from pathlib import Path

import markdown

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "site"  # generated Jekyll source; Jekyll writes the finished pages to _site/
TEMPLATE = ROOT / "docs" / "jekyll"  # layout, config and Gemfile
BASE = os.environ.get("ASSET_BASE", "").rstrip("/")  # "" = root-relative (same origin as the site)
GITHUB_USER = "nirbhik-cell"
REPO_NAME = "Q-Mech-Sim"
REPO = f"https://github.com/{GITHUB_USER}/{REPO_NAME}"
SITE = f"https://{GITHUB_USER}.github.io"
PROJECT_URL = f"{SITE}/{REPO_NAME}/"
TITLE = "QuantumMechanicsLab"


@dataclass(frozen=True)
class Page:
    slug: str  # "" for the index
    nav_label: str
    title: str
    lede: str
    sources: tuple[str, ...]  # Markdown files, relative to ROOT, concatenated in order
    eyebrow: str = "Computational physics · Quantum mechanics · 2026"


PAGES = [
    Page(
        "",
        "Overview",
        TITLE,
        "Quantum mechanics solved numerically, with every result checked against a known answer.",
        ("README.md",),
    ),
    Page(
        "infinite-well",
        "Phase 1: infinite well",
        "Phase 1: the infinite square well",
        "Theory, numerical method and validation for a particle in a box, solved by finite "
        "differences and compared with the exact eigenvalues and eigenfunctions.",
        (
            "docs/theory/infinite_well.md",
            "docs/numerical_methods/finite_differences.md",
            "docs/validation/phase1.md",
        ),
    ),
    Page(
        "harmonic-oscillator",
        "Phase 2: harmonic oscillator",
        "Phase 2: the quantum harmonic oscillator",
        "Zero-point energy, the equally spaced ladder, the Hermite eigenfunctions and the contrast "
        "with a classical oscillator, solved numerically and checked against exact results.",
        (
            "docs/theory/harmonic_oscillator.md",
            "docs/validation/phase2.md",
        ),
    ),
    Page(
        "finite-well",
        "Phase 3: finite well",
        "Phase 3: the finite square well",
        "Bound states from the matching conditions and from the sparse Hamiltonian, penetration "
        "into the forbidden region, and the limits to the infinite well and the delta function.",
        (
            "docs/theory/finite_well.md",
            "docs/validation/phase3.md",
        ),
    ),
    Page(
        "tunnelling",
        "Phase 4: tunnelling",
        "Phase 4: tunnelling and stationary scattering",
        "Transmission through barriers by a transfer matrix and by a finite-difference solver "
        "with transparent boundaries, resonant tunnelling in a double barrier, and superlattice "
        "minibands.",
        (
            "docs/theory/tunnelling.md",
            "docs/validation/phase4.md",
        ),
    ),
    Page(
        "time-evolution",
        "Phase 5: time evolution",
        "Phase 5: time evolution and propagators",
        "Spectral, Crank-Nicolson, split-operator and RK4 propagators compared on order in the "
        "time step, conservation of norm and energy, stability and cost, against exact solutions.",
        (
            "docs/theory/dynamics.md",
            "docs/validation/phase5.md",
        ),
    ),
    Page(
        "spin",
        "Phase 6: spin-1/2",
        "Phase 6: spin-1/2 systems",
        "Pauli algebra, the Bloch sphere, Stern-Gerlach measurement, Larmor precession, Rabi "
        "oscillations and the sign of a spinor under a 2 pi rotation.",
        (
            "docs/theory/spin.md",
            "docs/validation/phase6.md",
        ),
    ),
    Page(
        "decoherence",
        "Phase 7: decoherence",
        "Phase 7: density matrices and decoherence",
        "Mixed states, partial trace and entanglement, quantum channels, the Lindblad equation and "
        "the loss of coherence from tracing out a spin environment.",
        (
            "docs/theory/density.md",
            "docs/validation/phase7.md",
        ),
    ),
]

# Repository Markdown files that have a page of their own on the site.
DOC_TO_SLUG = {
    "docs/theory/spin.md": "spin",
    "docs/validation/phase6.md": "spin#phase-6-validation-report-spin-12",
    "docs/theory/density.md": "decoherence",
    "docs/validation/phase7.md": (
        "decoherence#phase-7-validation-report-density-matrices-and-decoherence"
    ),
    "docs/theory/dynamics.md": "time-evolution",
    "docs/validation/phase5.md": "time-evolution#phase-5-validation-report-time-evolution-and-propagators",
    "docs/theory/tunnelling.md": "tunnelling",
    "docs/validation/phase4.md": "tunnelling#phase-4-validation-report-tunnelling-and-stationary-scattering",
    "docs/theory/finite_well.md": "finite-well",
    "docs/validation/phase3.md": "finite-well#phase-3-validation-report-finite-square-well",
    "docs/theory/harmonic_oscillator.md": "harmonic-oscillator",
    "docs/validation/phase2.md": "harmonic-oscillator#phase-2-validation-report-harmonic-oscillator",
    "docs/theory/infinite_well.md": "infinite-well",
    "docs/numerical_methods/finite_differences.md": "infinite-well#finite-differences-sparse-matrices-and-eigensolvers",
    "docs/validation/phase1.md": "infinite-well#phase-1-validation-report-infinite-square-well",
}

MATH = re.compile(
    r"(?P<code>```.*?```|`[^`\n]*`)"
    r"|\$\$(?P<disp>.+?)\$\$"
    r"|\$(?P<inl>(?!\s)[^$\n]+?(?<!\s))\$",
    re.S,
)


def slugify(value: str, sep: str) -> str:
    """GitHub-style heading anchors."""
    value = re.sub(r"[^\w\- ]", "", value.strip().lower())
    return value.replace(" ", sep)


def render_markdown(text: str, rel: str) -> tuple[str, str]:
    """Markdown to HTML. ``rel`` is the path prefix from the page to the site root ("" or "../").

    Returns (html, table-of-contents html).
    """
    maths: list[tuple[str, str]] = []

    def protect(m: re.Match) -> str:
        if m.group("code") is not None:
            return m.group(0)
        if m.group("disp") is not None:
            maths.append(("disp", m.group("disp").strip()))
            return f"\n\nzzmath{len(maths) - 1}zz\n\n"
        maths.append(("inl", m.group("inl")))
        return f"zzmath{len(maths) - 1}zz"

    text = MATH.sub(protect, text)
    md = markdown.Markdown(
        extensions=["tables", "fenced_code", "toc", "codehilite", "sane_lists"],
        extension_configs={
            "toc": {
                "slugify": slugify,
                "permalink": "#",
                "permalink_title": "Link to this section",
            },
            "codehilite": {"css_class": "codehilite", "guess_lang": False},
        },
    )
    content = md.convert(text)

    def restore(m: re.Match) -> str:
        kind, tex = maths[int(m.group(1))]
        tex = html.escape(tex, quote=False)
        if kind == "disp":
            return f'<div class="arithmatex">\\[\n{tex}\n\\]</div>'
        return f'<span class="arithmatex">\\({tex}\\)</span>'

    content = re.sub(r"<p>zzmath(\d+)zz</p>", restore, content)
    content = re.sub(r"zzmath(\d+)zz", restore, content)

    # README <picture> (GitHub light/dark) -> an image pair that follows the site's theme toggle
    content = re.sub(
        r'<picture>\s*<source media="\(prefers-color-scheme: dark\)" srcset="[^"]*?([\w.-]+-dark\.png)">'
        r'\s*<img src="[^"]*?([\w.-]+\.png)" alt="([^"]*)">\s*</picture>',
        lambda m: _figure_pair(m.group(2), m.group(3), rel),
        content,
    )
    # Markdown images that point into results/figures/ -> the same pair
    content = re.sub(
        r'<img alt="([^"]*)" src="[^"]*?results/figures/([\w.-]+\.png)"\s*/?>',
        lambda m: _figure_pair(m.group(2), m.group(1), rel),
        content,
    )

    # Links: repository docs that have a site page go there; other repo files go to GitHub.
    def fix_link(m: re.Match) -> str:
        target = m.group(1)
        norm = re.sub(r"^(\.\./)+", "docs/", target) if target.startswith("../") else target
        for doc, slug in DOC_TO_SLUG.items():
            if norm.endswith(doc.removeprefix("docs/")) or norm == doc:
                return f'href="{rel}{slug.replace("#", "/#") if "#" in slug else slug + "/"}"'
        if re.match(r"(?:docs|quantum_mechanics|tests|scripts|notebooks)/|LICENSE$", target):
            return f'href="{REPO}/blob/main/{target}"'
        return m.group(0)

    content = re.sub(
        r'href="((?:\.\./)*(?:docs|quantum_mechanics|tests|scripts|notebooks)/[^"#]*|LICENSE)"',
        fix_link,
        content,
    )

    heads = re.findall(r'<h2 id="([^"]+)">(.*?)<a class="headerlink"', content, re.S)

    def plain(fragment: str) -> str:
        return re.sub(r"^\d+\.\s*", "", re.sub(r"<[^>]+>", "", fragment).strip())

    toc = "".join(f'<li><a href="#{i}">{plain(t)}</a></li>' for i, t in heads)
    return content, toc


def _figure_pair(name: str, alt: str, rel: str) -> str:
    light = name.replace("-dark.png", ".png")
    dark = light.replace(".png", "-dark.png")
    alt = html.escape(alt, quote=True)
    return (
        f'<img class="fig-light" src="{rel}figures/{light}" alt="{alt}">'
        f'<img class="fig-dark" src="{rel}figures/{dark}" alt="{alt}">'
    )


def load_body(page: Page) -> str:
    parts = []
    for src in page.sources:
        text = (ROOT / src).read_text(encoding="utf-8")
        if page.slug == "":
            # the page supplies its own title, badge row and tagline
            m = re.search(r"^\*\*([^\n]+)\*\*\s*$", text, re.M)
            if not m:
                sys.exit("README tagline not found")
            text = text[m.end() :]
            text = text.split("\n## License")[0]
            text = re.sub(r"\n## Installation.*?(?=\n## )", "\n", text, flags=re.S)
        else:
            # one h1 per source becomes an h2 section; deeper headings shift down one level
            text = re.sub(r"^(#{1,5}) ", lambda m: "#" + m.group(1) + " ", text, flags=re.M)
        parts.append(text.strip())
    return "\n\n".join(parts)


def build_page(page: Page) -> str:
    """A Jekyll page: front matter for the layout, then the rendered HTML, protected from Liquid."""
    rel = "" if page.slug == "" else "../"
    content, toc = render_markdown(load_body(page), rel)
    front = {
        "layout": "default",
        "slug": page.slug,
        "title": page.title,
        "lede": page.lede,
        "eyebrow": page.eyebrow,
        "canonical": PROJECT_URL + (page.slug + "/" if page.slug else ""),
        "toc": toc,
    }
    header = "".join(f"{key}: {json.dumps(value)}\n" for key, value in front.items())
    return f"---\n{header}---\n{{% raw %}}\n{content}\n{{% endraw %}}\n"


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def config() -> str:
    """The checked-in Jekyll settings plus the two addresses defined in this script."""
    base = (TEMPLATE / "_config.yml").read_text(encoding="utf-8")
    return f"{base}repo: {json.dumps(REPO)}\nproject_url: {json.dumps(PROJECT_URL)}\n"


def main() -> None:
    if OUT.exists():
        shutil.rmtree(OUT)
    shutil.copytree(TEMPLATE, OUT)
    for page in PAGES:
        target = OUT / page.slug / "index.html" if page.slug else OUT / "index.html"
        write(target, build_page(page))
        print("wrote", target.relative_to(ROOT))
    nav = [{"slug": p.slug, "label": p.nav_label} for p in PAGES]
    write(OUT / "_data" / "nav.json", json.dumps(nav, indent=2))
    write(OUT / "_data" / "build.json", json.dumps({"asset_base": BASE}))
    write(OUT / "_config.yml", config())
    figures = ROOT / "results" / "figures"
    shutil.copytree(figures, OUT / "figures")
    print(f"copied {len(list(figures.glob('*.png')))} figures")


if __name__ == "__main__":
    main()
