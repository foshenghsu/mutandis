# Deploying the web front end on Render

Render's free tier runs this app unchanged. It is the fallback when Hugging Face
will not: a new Hugging Face account cannot run a Gradio Space without paying, and
cannot use the free ZeroGPU route until the account is 30 days old.

What the free tier gives you, as Render's own pages state it: 512 MB of memory,
0.1 CPU, and 750 instance hours per month per workspace. The service **spins down
after 15 minutes without inbound traffic** and takes about a minute to wake. Local
files do not survive a restart, which costs nothing here because the cache is a
cache. Render may restart a free service at any time.

The slow first load is the real price. Anyone following a link to a cold service
waits about a minute, which matters if the link is on a job application.

## Steps

1. Sign in at <https://render.com> with the GitHub account that owns the
   repository.
2. New → Web Service, and pick `foshenghsu/mutandis`.
3. Settings to give it:
   - Runtime: Python 3
   - Build command: `pip install -r requirements.txt`
   - Start command: `python app.py`
   - Instance type: Free
4. Deploy. The public URL appears at the top of the service page.

Render sets `PORT`, which `app.py` reads, and sets `RENDER`, which is how `app.py`
knows to bind to every interface instead of the loopback address. Neither needs
configuring.

## Do not set an API key as an environment variable

Same rule as every other deployment. `app.py` never reads `ANTHROPIC_API_KEY` from
its environment, so setting one would put a key on a public server for no benefit.
Visitors type their own or skip the literature step. See `tests/test_app.py`.
