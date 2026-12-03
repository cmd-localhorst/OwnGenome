# Use Your Results from an AI Client

**Experimental.** The tools and their answers may change in any minor release.

## What This Does

`og mcp` lets an AI client answer questions about your runs and your report. It works with Claude Code, Claude Desktop, Codex, Cursor, VS Code and Gemini CLI. It is an MCP server (Model Context Protocol), part of `og`, OwnGenome's one binary.

You can ask, for example:

- "Is my run done? Which step failed?"
- "What does my report say I should tell my prescriber?"
- "Which carrier results does my report list?"

The server reads what your run already wrote. It does not interpret variants again, so its answers match your report and the [live site](live-site.md).

It has two tools in this version:

| Tool | What it answers | Level |
|---|---|---|
| `og_status` | Where each sample's run and report stand: run state, failed steps, report state, ClinVar release, and which kinds of result are closed. No finding and no count of findings. | `status` |
| `og_findings` | What the report says, one page at a time, by level (`act`, `medicine`, `review`, `carrier`, `trust`) or by gene. Each finding comes with its text, its evidence and the first sentence of its caveat. | `findings` |

## What leaves your computer

The server itself makes no network call, opens no port and never writes in your genome folder. But every answer goes to the AI client, and from there to the client's model provider. The provider may keep it in its chat history. A genome cannot be changed once it leaks. So:

- **The default level is `status`.** It shares no finding: only run state, step names and the report's state.
- **The `findings` level shares what your report says.** The server refuses to start at that level until you add `--acknowledge-disclosure` (or `"acknowledge_disclosure": true` in the config file).
- **Two kinds of result stay closed, even at the `findings` level, until you open them for one sample:**
    - `act`: results to take to a doctor.
    - `sensitive`: results in sensitive genes, which are APOE, the ACMG cancer and heart genes, prion and repeat genes, and the APOE polygenic score.
- **Some results never open.** When a run switched secondary findings off, or when the server cannot tell the setting, no finding in an ACMG SF gene is shared. The server reads the setting the way the pipeline does: the sample folder's saved choice first, then what the run recorded, then its command (`CPSR_SECONDARY_FINDINGS=` or `--cpsr_secondary_findings`). Where the pipeline would assume "on" because nothing is recorded, the server counts it as "cannot tell". A run limited with `TOOLS=` also counts as "cannot tell", unless it explicitly turned secondary findings on.
- **A child's results never open.** For a person a family lists with a parent, `open` is ignored. The same happens for every sample while a family folder cannot be read.

A closed result leaves no trace. It is not listed, not counted, and it changes no other answer. Instead, each answer lists which kinds are closed, so the agent can say "results to act on are closed by your settings" rather than "nothing to act on". These settings change only what this server shares. They do not change your report or the live site.

Only the samples you name are served, under names you pick (aliases). A folder you did not name is answered as if it did not exist. A result that names another sample, such as a match of two runs of the same person or the couple screen, is not shared. Neither is a row the report could not read.

## Install

`og mcp` is in the `og` you already have: `./scripts/setup.sh --og` installs it ([The Rust core](rust.md)). Point clients at that binary by its absolute path.

## Set it up

Write a config file, for example `~/.config/owngenome/mcp.json`:

```json
{
  "genome_dir": "/absolute/path/to/your/GENOME_DIR",
  "share": "findings",
  "acknowledge_disclosure": true,
  "samples": { "me": "FOLDER" },
  "open": { "me": [] }
}
```

- `samples` maps an alias to a sample folder under `genome_dir`. An alias starts with a lower-case letter or a digit, then lower-case letters, digits, `_` or `-`, up to 32 characters in all. Clients only ever see the alias.
- `open` lists, per alias, the kinds you open: `"act"`, `"sensitive"`, both, or none.
- The server refuses a config file that others can write to (`chmod go-w` it).

Then print the line or block for your client:

```bash
og mcp --print-config claude-code --config ~/.config/owngenome/mcp.json
```

For Claude Code and Codex it prints the command that adds the server. For Claude Desktop, Cursor, Gemini CLI and VS Code it prints the JSON block for the client's MCP settings. Run in a terminal, it also lists the sample folders it finds, so you can pick aliases. That list goes to the terminal only, never to a client.

The same settings work as flags: `--genome-dir DIR`, `--share status|findings`, `--acknowledge-disclosure` and `--sample ALIAS=FOLDER`. These flags win over the config file, except `--sample`. It adds a sample to the config file's `samples`, and it refuses an alias that the config file gives to another folder. Prefer the config file: flags show in the process list.

## Open or close a kind of result

Edit `open` in the config file, then restart the client (or the server). For example, `"open": { "me": ["act"] }` opens the results to act on for `me`. The AI client cannot change this: no tool changes the settings.

To stop sharing findings, set `"share": "status"`, or remove the server from the client.

## The audit log

The server writes one line per call to `mcp-audit.jsonl` in its state folder (default `~/.local/state/owngenome/mcp/`, mode 0600). A line says when, which client, which tool, which alias and how the call ended. It never holds a gene, a finding or any part of an answer. If the line cannot be written, the call returns nothing. `--state-dir DIR` moves the folder. It must be outside the genome folder.

## Use it over ssh

When the genome is on another machine, the client can start the server there over ssh. The data stays on its machine and nothing new listens on the network:

```json
{ "mcpServers": { "owngenome": { "command": "ssh", "args": ["HOST", "/absolute/path/to/og", "mcp", "--config", "/absolute/path/to/mcp.json"] } } }
```

## Answers in detail

- `og_findings` takes `sample`, `level`, `gene` (an HGNC symbol in upper case), `limit` (1 to 50, default 10) and `offset`. Counts per level and the lists of what the run did not assess come with the first page only.
- Each answer carries `basis`: when the report was written, its ClinVar release and the og version. A new report between two pages shows there.
- An answer is at most 64 KiB. A page that would be larger holds fewer findings and says `truncated: true`.
- Errors come back as `{code, message, next_steps}`: `unknown_sample`, `no_sample_selected`, `not_ready`, `updating`, `too_large`, `invalid_argument` and `audit_unavailable`.

Why the server is built this way, and what later versions add: [the design](https://github.com/GeiserX/OwnGenome/blob/main/docs/design/mcp.md).
