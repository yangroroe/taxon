#!/usr/bin/env bash
# Maintenance check for the documents that instruct a user or Claude.
# plugin validate checks the manifests, never the Markdown, so this catches what it cannot.
#
# Scope: README.md, CLAUDE.md, every skill's SKILL.md and every shared page - the files shipped to
# tell someone what to do.
# Deliberately NOT scanned: docs/ (design records, which quote the author's real paths as evidence) and
# CHANGELOG.md (history, where old paths are accurate). Those are records, not instructions.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
SKILLS=(plugins/taxon/skills/*/SKILL.md)
SHARED=(plugins/taxon/shared/*.md)
FILES=(README.md CLAUDE.md "${SKILLS[@]}" "${SHARED[@]}")
MKT=$(python3 -c "import json;print(json.load(open('.claude-plugin/marketplace.json'))['name'])")
if [ "${#SKILLS[@]}" -eq 0 ] || [ ! -e "${SKILLS[0]}" ]; then
  echo "no SKILL.md found under plugins/taxon/skills - nothing to check"; exit 1
fi
fail=0

# 1. A path into somebody's home. Catches the absolute form AND the tilde form, which is how the old
#    skill actually wrote them. The configured interpreter default is the one allowed absolute path.
# Allowed literals are removed from each line first, so a line cannot escape by also containing one.
ALLOW='s#/home/ouyangjfc/home/yylim/miniconda3/envs/gongbaiwan/bin/python##g; s#~/\.ssh##g; s#~/\.claude##g; s#~/\.git-credentials##g; s#~/taxon##g'
if grep -n -E '(/home/[a-z][a-z0-9_-]*|~/)' "${FILES[@]}" | sed "$ALLOW" \
   | grep -n -E '(/home/[a-z][a-z0-9_-]*|~/)'; then
  echo "^ a path into a home directory in instructions - use the user_config values"; fail=1
fi

# 2. A user_config key that is not declared in plugin.json. Such a key renders literally into
#    instructions Claude then follows. The whitelist is derived from the manifest, never duplicated.
KEYS=$(python3 -c "
import json
print('|'.join(json.load(open('plugins/taxon/.claude-plugin/plugin.json'))['userConfig']))")
if grep -n -o -E '\$\{user_config\.[A-Za-z0-9_-]*\}' "${FILES[@]}" \
   | grep -v -E "\\\$\{user_config\.($KEYS)\}"; then
  echo "^ user_config key not declared in plugin.json (declared: $KEYS)"; fail=1
fi

# 2b. Substitution happens in SKILL.md only - verified by probe. A reference file renders the
#     placeholder literally, which is worse than writing the path, so it is an error anywhere else.
if grep -n -o -E '\$\{user_config\.[A-Za-z0-9_-]*\}' README.md CLAUDE.md "${SHARED[@]}"; then
  echo "^ user_config only substitutes in SKILL.md; elsewhere it renders literally"; fail=1
fi

# 3. The dataset layout that no longer exists, in any spelling, and the deleted bundle.
if grep -n -E 'datasets/pbmc/|bundle/' "${FILES[@]}"; then
  echo "^ stale dataset layout or a reference to the deleted bundle"; fail=1
fi

# 4. Personalisation: these documents ship to six other people.
if grep -n -E '([A-Z][a-z]+ ){2}(runs|runs it|leaves|left)|Ask ([A-Z][a-z]+ ){2}|-u yylim|leaves? the lab|[A-Z][a-z]+ [A-Z][a-z]+.s (home|account|personal|separate)' "${FILES[@]}"; then
  echo "^ names an individual, or refers to someone leaving, where it means whoever installed this"; fail=1
fi

# 5. The README must carry a working install command.
if [ ! -s README.md ]; then
  echo "MISSING README.md"; fail=1
elif ! grep -q "plugin install taxon@$MKT" README.md; then
  echo "README.md does not carry the install command for marketplace '$MKT'"; fail=1
fi

# 6. A marketplace name that is not the one in marketplace.json. The install string is what people
#    type; a stale one sends them to a marketplace they have not added. CHANGELOG.md records history.
if grep -n -E "taxon@[A-Za-z0-9_-]+|marketplace (add|update|remove) [A-Za-z0-9_-]+" "${FILES[@]}" \
   | grep -v -E "taxon@$MKT|marketplace (add|update|remove) ($MKT|~|\\.|/|<)"; then
  echo "^ a marketplace name other than '$MKT' (from .claude-plugin/marketplace.json)"; fail=1
fi

# 7. The old skill folder is gone; nothing may still point at it.
if grep -n -E "skills/pbmc-pipeline" "${FILES[@]}"; then
  echo "^ points at the deleted pbmc-pipeline skill folder"; fail=1
fi

# 8. A plugin cache path keyed by a marketplace name that is no longer ours. Condition 1 strips
#    ~/.claude from the line, and condition 6 only looks at install strings, so neither sees this.
if grep -n -E "plugins/cache/[A-Za-z0-9_-]+/" "${FILES[@]}" | grep -v -E "plugins/cache/($MKT|<)"; then
  echo "^ a plugin cache path under a marketplace name other than '$MKT'"; fail=1
fi

# 9. A link to a page this restructure deleted. Templates are scanned here too: a generated script
#    carries its docstring to every dataset folder.
if grep -n -E '(new-dataset|workflow-prompts|setup)\.md' "${FILES[@]}" templates/*.py; then
  echo "^ points at a page that no longer exists (new-dataset.md, workflow-prompts.md, setup.md)"; fail=1
fi

# 10. annotation.md is read in full by run1_annot_claudeLabel, which must never edit annot.py.
#     A page telling it to set pipeline settings re-creates the boundary this split removed.
A=plugins/taxon/shared/annotation.md
if [ -f "$A" ]; then
  if grep -n -E 'set .?(SUBCLUSTER|RES|INTEGRATE_BY|RUN)[^.]{0,60}(in annot|directly)' "$A"; then
    echo "^ annotation.md tells the labelling skill to edit annot.py settings"; fail=1
  fi
  if grep -q -E 'SUBCLUSTER_RES' "$A" && ! grep -q -E '[Dd]elete[^\n]{0,60}claude\.output\.csv' "$A"; then
    echo "annotation.md changes a subcluster resolution without the template-deletion rule"; fail=1
  fi
fi

# 11. The update story that was proved wrong on 2026-12-16: installing COPIES the plugin, keyed by
#     version, so a pull alone never updates a skill. Any document still saying otherwise sends a
#     teammate to run a stale cached copy, which already happened once for a day.
if grep -n -i -E "loads in place|no separate plugin|templates and the skill together|take[s]? effect at the next session|/reload-plugins" "${FILES[@]}"; then
  echo "^ claims a pull alone updates the skills; the install copies them, keyed by version"; fail=1
fi

[ "$fail" -eq 0 ] && echo CLEAN
exit $fail
