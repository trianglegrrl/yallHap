# yallhap install-skill

Install this skill where Claude Code finds personal skills, or into any directory.

## Synopsis

```bash
yallhap install-skill
```

## Arguments and options

| Option | Default | Meaning |
|--------|---------|---------|
| `--dest` | ~/.claude/skills/yallhap | Directory to install into; `~` is expanded |
| `--force` | off | Replace an earlier copy of the yallHap skill at `--dest` |

## Examples

After upgrading yallHap, so the skill matches the new version:

```bash
yallhap install-skill --force
```

## Caveats

- It never replaces a directory that holds anything but a yallHap skill, and refuses a
  symbolic link. A refusal exits 2 with a one-line reason.
- It swaps in the new copy whole: if that fails, the earlier copy stays as it was.
