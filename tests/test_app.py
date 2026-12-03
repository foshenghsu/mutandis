"""The web front end, tested only where it could cost someone money.

The app is a wrapper: what it renders is already covered by the report tests. What
is not covered anywhere else is its one security property, which is that a visitor
can never spend the key belonging to whoever deployed it. That is what these test.
"""

from __future__ import annotations

import os
import sys

import pytest

gr = pytest.importorskip("gradio", reason="the web front end is optional")

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import app  # noqa: E402


def test_the_literature_step_is_refused_when_the_visitor_gives_no_key(monkeypatch):
    """The owner's environment key must not be reachable from the web form.

    This is the test this file exists for. On a public deployment the environment
    holds the deployer's key, and anything that falls back to it turns their bill
    into a stranger's budget.
    """
    monkeypatch.setenv("ANTHROPIC_API_KEY", "sk-ant-the-owners-key")

    def explode(*args, **kwargs):
        raise AssertionError("assess was called without a key from the visitor")

    monkeypatch.setattr(app, "fetch_protein", explode)

    out = app.run("P00918", "H94A", use_literature=True, api_key="   ", papers=3)
    assert "your own Anthropic API key" in out


def test_nothing_runs_without_both_fields():
    assert "Give both" in app.run("P00918", "", False, "", 3)
    assert "Give both" in app.run("", "H94A", False, "", 3)


def test_a_key_that_somehow_reached_the_report_is_redacted(monkeypatch):
    """Belt and braces: if a key ever appears in rendered text, it is removed."""
    key = "sk-ant-leaked-value"
    monkeypatch.setattr(app, "fetch_protein", lambda *a, **k: _Stub())
    monkeypatch.setattr(app.notation, "parse", lambda *a, **k: object())
    monkeypatch.setattr(app, "assess", lambda *a, **k: object())
    monkeypatch.setattr(app, "render", lambda _: f"the key was {key} in the text")

    out = app.run("P00918", "H94A", False, key, 3)
    assert key not in out
    assert "[key redacted]" in out


class _Stub:
    sequence = "MSHHWGYGKHNGPEHWHKDFPIAKGERQSPVDIDTHTAKYDPSLKPLSVSYDQATSLRILNNGHAFNVEFDDSQDKAVLKGGPLDGTYRLIQFHFHWGSLDGQGSEHTVDKKKYAAELHLVHWNTKYGDFGKAVQQPDGLAVLGIFLKVGSAKPGLQKVVDVLDSIKTKGKSADFTNFDPRGLLPESLDYWTYPGSLTTPPLLECVTWIVLKEPISVSSEQVLKFRKLNFNGEGEPEELMVDNWRPAQPLKNRQIKASFK"
    accession = "P00918"
    entry_name = "CAH2_HUMAN"
    sequence_version = 2
