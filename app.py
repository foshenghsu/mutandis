"""A web front end for mutandis, for people who should not have to install Python.

This is a wrapper and nothing more. It parses two text boxes, calls
:func:`mutandis.assess.assess`, and renders the same markdown the command line
writes. No assessment logic lives here, and deleting this file changes nothing
about what the tool concludes. That is deliberate: a demo that quietly behaves
differently from the real thing is worse than no demo.

**The key rule.** This app uses only an API key typed into the box by the person
in front of it. It never reads ``ANTHROPIC_API_KEY`` from the environment, even
when one is set. On a public deployment the environment holds the owner's key,
and reading it would let every visitor spend the owner's money. Everything except
the literature step runs with no key at all, so a visitor who types nothing still
gets most of the report.

Run locally:  python app.py
Deploy:       any host that runs ``python app.py``; Hugging Face Spaces reads
              this file and requirements.txt with no other configuration.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

import gradio as gr

from mutandis import __version__, notation
from mutandis.assess import assess
from mutandis.literature import DEFAULT_MODEL
from mutandis.net import Fetcher, FetchError, NotFound
from mutandis.report import render
from mutandis.uniprot import fetch_protein

#: Papers the demo will read at most. Lower than the command line's eight, because
#: each one is a request against a stranger's key and a first look does not need
#: eight of them.
DEMO_PAPERS = 3

INTRO = """
Give a protein and a single substitution. You get back what is known about that
position, what the substitution changes, and — stated plainly — what could not be
assessed.

There is no overall score. The report answers four questions separately and labels
each with the evidence behind it, because a well-supported structural call should
not be able to carry an unsupported claim about interactions.
"""

LITERATURE_NOTE = """
Off by default. It searches Europe PMC and has a language model read what comes
back, and every claim it reports carries the sentence it came from, quoted and
checked against the retrieved text. It needs an Anthropic API key, which costs
money per run, so it uses **your** key and nothing else: this app never reads a
key from its environment. The key is used for your request and not stored.
"""


def run(
    protein_id: str,
    mutation: str,
    use_literature: bool,
    api_key: str,
    papers: int,
) -> str:
    """One assessment, with every expected failure turned into a readable sentence."""
    # A textbox the visitor never touched arrives as None, not as an empty string.
    protein_id = (protein_id or "").strip()
    mutation = (mutation or "").strip()
    api_key = (api_key or "").strip()
    if not protein_id or not mutation:
        return "Give both a protein and a mutation, for example `P00918` and `H94A`."

    if use_literature and not api_key:
        return (
            "The literature step needs your own Anthropic API key in the box above. "
            "Untick it to run everything else, which needs no key."
        )

    fetcher = Fetcher()
    try:
        protein = fetch_protein(protein_id, fetcher)
    except NotFound as exc:
        return f"{exc}"
    except FetchError as exc:
        return f"Could not reach the data source: {exc}"

    if not protein.sequence:
        return f"{protein.accession} carries no sequence, so nothing can be checked."

    try:
        sub = notation.parse(mutation, protein.sequence)
    except notation.SequenceMismatch as exc:
        return (
            f"{exc}\n\n{protein.accession} ({protein.entry_name}) has "
            f"{len(protein.sequence)} residues, sequence version "
            f"{protein.sequence_version}. If your numbering comes from another "
            "isoform, give that accession directly, for example `P00918-2`."
        )
    except notation.NotationError as exc:
        return f"{exc}"

    try:
        result = assess(
            protein,
            sub,
            fetcher,
            use_literature=use_literature,
            literature_papers=int(papers),
            literature_key=api_key or None,
        )
    except FetchError as exc:
        return f"Could not reach the data source: {exc}"

    report = render(result)
    # Last line of defence. Nothing in the report is built from the key, but a key
    # that reached the page even once would be a key the person has to revoke, and
    # the cost of checking is one string comparison.
    if api_key and api_key in report:
        report = report.replace(api_key, "[key redacted]")
    return report


# analytics_enabled=False stops Gradio phoning home about this app's usage. The
# Blocks API has no flagging, so there is no path that writes an input to disk.
with gr.Blocks(title=f"mutandis {__version__}", analytics_enabled=False) as demo:
    gr.Markdown("# mutandis")
    gr.Markdown(INTRO)

    with gr.Row():
        protein_box = gr.Textbox(
            label="Protein",
            placeholder="P00918, CAH2_HUMAN, or CA2 human",
            scale=2,
        )
        mutation_box = gr.Textbox(
            label="Mutation",
            placeholder="H94A, p.His94Ala",
            scale=1,
        )

    with gr.Accordion("Read the papers too (optional)", open=False):
        gr.Markdown(LITERATURE_NOTE)
        literature_box = gr.Checkbox(label="Read papers from Europe PMC", value=False)
        key_box = gr.Textbox(
            label="Your Anthropic API key",
            placeholder="sk-ant-...",
            type="password",
        )
        papers_box = gr.Slider(
            label="Papers to read (one request each)",
            minimum=1,
            maximum=DEMO_PAPERS,
            value=DEMO_PAPERS,
            step=1,
        )
        gr.Markdown(f"The model that reads them is `{DEFAULT_MODEL}`.")

    go = gr.Button("Assess", variant="primary")
    out = gr.Markdown(label="Report")

    gr.Examples(
        examples=[
            ["P00918", "H94A"],
            ["P04637", "R175H"],
            ["P0A6F5", "D87A"],
            ["Q13148", "A315T"],
        ],
        inputs=[protein_box, mutation_box],
        label="Try one of these",
    )

    gr.Markdown(
        "Source and licences: [github.com/foshenghsu/mutandis]"
        "(https://github.com/foshenghsu/mutandis). The data this tool reads is "
        "licensed by the databases that publish it, not by this tool. See NOTICE.md."
    )

    inputs = [protein_box, mutation_box, literature_box, key_box, papers_box]
    go.click(run, inputs=inputs, outputs=out)
    mutation_box.submit(run, inputs=inputs, outputs=out)


if __name__ == "__main__":
    # Bind to every interface only where a host requires it. A platform that puts a
    # proxy in front of the app needs us on 0.0.0.0; a laptop does not, and binding
    # wide there quietly publishes the app to whatever network you are sitting on.
    # SPACE_ID is Hugging Face, RENDER is Render. PORT alone is not a signal: it is
    # also how you pick a port when testing locally.
    hosted = any(os.environ.get(name) for name in ("SPACE_ID", "RENDER"))
    host = "0.0.0.0" if hosted else "127.0.0.1"
    demo.launch(
        server_name=host,
        server_port=int(os.environ.get("PORT", 7860)),
        share=False,
        enable_monitoring=False,
    )
