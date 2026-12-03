# Deploying the web front end as a Hugging Face Space

A Space is three files: this folder's `README.md` and `requirements.txt`, plus a
copy of `app.py` from the repository root. It holds no copy of the source. The
requirements file installs `mutandis` from GitHub, so pushing to `main` and then
rebuilding the Space is how the deployed app gets new code.

The front matter in `README.md` is what tells Hugging Face this is a Gradio app
and which file to run. Without it the Space will not start.

Verified on 2026-12-02: a clean Python 3.13 environment installed `mutandis` from
`git+https://github.com/foshenghsu/mutandis@main`, and `app.py` served the form.

## What a new account cannot do

Checked on 2026-12-02 against a newly created account. Pushing the files works,
but the Space will not start:

- CPU Basic returns `Quota exceeded for flavor cpu-basic (requested=1):
  current=0, limit=0`.
- ZeroGPU returns 402: "Your account must be at least 30 days old to host
  ZeroGPU Spaces for free. Subscribe to PRO to host Spaces with ..."

So this route needs either PRO at $9 a month, or an account older than 30 days
for the ZeroGPU path. `../render/HOWTO.md` is the free alternative.

## Steps

1. Create the Space at <https://huggingface.co/new-space>. Choose the Gradio SDK,
   licence MIT, hardware CPU Basic, visibility Public.
2. Clone it. Take the URL from the "Clone repository" dialog on the Space page
   rather than assuming the format.
3. Copy in `app.py` from the repository root, and this folder's two files.
4. `git add . && git commit && git push`. The Space rebuilds on every push.

## Do not set an API key on the Space

`app.py` never reads `ANTHROPIC_API_KEY` from its environment, so setting one as a
Space secret would achieve nothing except putting a key on a server where every
visitor's request could have reached it, had the code been different. Visitors
type their own key or go without the literature step. See `tests/test_app.py`.
