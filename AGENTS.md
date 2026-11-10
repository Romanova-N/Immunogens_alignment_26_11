# Agent instructions

These instructions apply to every coding agent working in this repository
(Claude Code, Codex, Cursor, Copilot, ...) and to human collaborators.
Detailed standards are in `RULES.md`, which is the source of truth.

## At the start of every session

1. Read `HANDOFF.md` for the current state and the next step.
   It is a handoff note, not proof that an analysis has been run: verify its claims against the code and outputs.
2. Read `RULES.md` before editing code, analyses, configuration or results.
3. Before making scientific decisions, read `docs/project_context.md` (and `docs/project_context.private.md`
   if present), `data/README.md` and `metadata/README.md`.
4. Run `git status --short` and preserve any existing uncommitted work.

## Hard limits

IMPORTANT:
- Never modify or delete anything in `data/raw/`
- Never read, print, copy or search for credentials: `.env`, `refs.env`, `~/.ssh`, `~/.config`, tokens, API keys
- Do not run `git push`, do not connect to remote servers, do not upload data anywhere
- Ask before deleting files, overwriting results, or making large changes across many files

## Working agreement

- For tasks with several steps, first propose a short plan and wait for approval
- Make the smallest complete change; one task at a time
- If a request is ambiguous or conflicts with `RULES.md`, ask instead of guessing
- Choices that affect scientific conclusions are mine: propose options with trade-offs, don't pick silently
- Never invent biological metadata, sample relationships, statistical independence or results
- If you notice a problem outside the current task, mention it; don't fix it unasked

## Before finishing a task

1. Run the changed notebook or script on the test data. Notebooks must run cleanly top to bottom
   (restart kernel and run all).
2. If code changed, run `pre-commit run --files <changed files>`.
3. Review the diff for data files, private paths, sample details and secrets.
4. Report briefly:
   - what changed and what you ran, with the outcome
   - what could **not** be verified (e.g. needs full data or the server)
   - scientific impact: which outputs must be regenerated, which assumptions changed ("none" if none)
5. Update `HANDOFF.md` if the state, a decision or the next step changed,
   and add a dated entry to `docs/notes.md`.
