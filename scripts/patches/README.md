# One-off patches (already applied)

Each script here made one set of exact-match edits to the manuscript, the BMC converter or a
config file, with a dry run and a backup, and refused to write if any target text had changed.
They are kept as an audit trail of what changed and why (each docstring gives the reason and the
numbers involved). They have all been applied; rerunning one will fail its match checks, by design.
Their `REPO` path assumes `scripts/`, so run from history (`git show <commit>:scripts/<name>`) if a
rerun is ever needed.
