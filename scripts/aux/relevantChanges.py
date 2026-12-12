#!/usr/bin/env python3
"""Report which commits between two revisions could change the results of a given model.

Given a model (as a parameter file and/or the HDF5 output of a run of it), this script works out
which source files that model actually uses, then sorts the commits between a base revision (the
snapshot a project branch is built on) and a target revision (usually ``origin/master``) into:

* commits that touch an implementation the model selects, or the class it belongs to;
* commits that touch shared code the model reaches (infrastructure modules, implementations that
  are constructed internally by code the model uses);
* commits that touch the build system or code generator;
* commits that touch nothing the model uses.

It also lists the parameter-file migrations (``scripts/aux/migrations.xml``) registered between the
two revisions that would rewrite the given parameter file, and flags commits that change a default
value.

The analysis is static and conservative: it errs toward reporting a commit as relevant. It is a way
to shorten the list of commits to read, not a guarantee that the other commits are harmless.

Usage (from the root of a Galacticus checkout):

  ./scripts/aux/relevantChanges.py --parameters myModel.xml
  ./scripts/aux/relevantChanges.py --output myModel.hdf5 --base stable-2026-12 --target origin/master

The HDF5 output of a model is the more accurate input: its ``Parameters`` group records every
parameter the model read, including the classes it used by default.
"""

import argparse
import os
import re
import subprocess
import sys
from collections import defaultdict

from lxml import etree

# Conventional Commits types that do not change what the code computes. Commits of these types are
# counted but not listed unless --all-types is given.
TYPES_HIDDEN = {"style", "docs", "test", "ci", "chore"}

# Relevance levels, most relevant first.
LEVEL_DIRECT = 0
LEVEL_SHARED = 1
LEVEL_BUILD  = 2
LEVEL_UNUSED = 3
LEVEL_NONE   = 4
LEVEL_NAMES  = {
    LEVEL_DIRECT: "Touches code your model selects",
    LEVEL_SHARED: "Touches shared code your model reaches",
    LEVEL_BUILD : "Touches the build system or code generator",
    LEVEL_UNUSED: "Touches only source code your model does not use",
    LEVEL_NONE  : "Touches no source code (documentation, tests, parameter files, tooling)",
}

SOURCE_SUFFIXES = (".F90", ".f90", ".Inc", ".inc", ".F", ".c", ".cpp", ".h")
RE_DIRECTIVE    = re.compile(r"!!\[(.*?)!!\]", re.DOTALL)
RE_ROOT_TAG     = re.compile(r"<\s*([A-Za-z_]\w*)")
RE_MODULE       = re.compile(r"^\s*module\s+(?!procedure\b)([A-Za-z_]\w*)\s*$", re.IGNORECASE | re.MULTILINE)
RE_USE          = re.compile(r"^\s*use\s*(?:,\s*intrinsic\s*)?(?:::)?\s*([A-Za-z_]\w*)", re.IGNORECASE | re.MULTILINE)
RE_WORD         = re.compile(r"[A-Za-z_]\w*")
RE_BUILDER      = re.compile(r"<objectBuilder\b[^>]*>", re.DOTALL)
RE_COMMIT_TYPE  = re.compile(r"^([a-z]+)(\([^)]*\))?(!)?:")
RE_DEFAULT_EDIT = re.compile(r"^[+-](?![+-]).*(<defaultValue>|<default>|<isDefault>)")


def git(*arguments, check=True):
    """Run a git command in the repository and return its standard output."""
    result = subprocess.run(["git", *arguments], cwd=REPOSITORY, capture_output=True, text=True)
    if check and result.returncode != 0:
        sys.exit(f"git {' '.join(arguments)} failed:\n{result.stderr}")
    return result.stdout


def capitalize_first(text):
    return text[0].upper() + text[1:] if text else text


def lower_first(text):
    return text[0].lower() + text[1:] if text else text


def clean_for_references(text):
    """Remove documentation from source text, so that a class named only in prose is not counted as used.

    Comment lines and ``!!{ ... !!}`` documentation blocks are dropped, as are ``<description>`` elements
    inside directive blocks. The rest of each directive block is kept, because directives such as
    ``referenceConstruct`` name the implementations that code constructs.
    """
    kept = []
    in_directive = False
    in_documentation = False
    in_description = False
    for line in text.splitlines():
        stripped = line.strip()
        if in_documentation:
            if stripped.startswith("!!}"):
                in_documentation = False
            continue
        if stripped.startswith("!!{"):
            in_documentation = not stripped.endswith("!!}") or stripped == "!!{"
            continue
        if stripped.startswith("!!["):
            in_directive = True
            continue
        if stripped.startswith("!!]"):
            in_directive = False
            continue
        if in_directive:
            if in_description:
                if "</description>" in stripped:
                    in_description = False
                continue
            if "<description>" in stripped or stripped.startswith("<description"):
                in_description = "</description>" not in stripped
                continue
            kept.append(line)
            continue
        if stripped.startswith("!"):
            continue
        kept.append(line.split("!", 1)[0])
    return "\n".join(kept)


class SourceIndex:
    """An index of the classes, implementations, components and modules in a source tree."""

    def __init__(self, root):
        self.root           = root
        self.classes        = {}                # class name -> {"file": path, "default": name}
        self.class_of_lower = {}                # lower-case class name -> class name
        self.implementations = {}               # lower-case implementation name -> {"class", "name", "files"}
        self.components     = {}                # (class, name) -> {"files", "default"}
        self.aliases        = {}                # parameter name -> class name (objectBuilder parameterName)
        self.modules        = {}                # lower-case module name -> path
        self.uses           = {}                # path -> set of lower-case module names
        self.words          = {}                # path -> set of lower-case identifiers
        self.owner          = {}                # path -> ("implementation", key) | ("component", key) | ("class", name)
        self.functions      = defaultdict(set)  # path -> extra files named in <functions> elements
        self._read()

    def _read(self):
        candidates = []  # (path, tag, implementation name)
        component_files = defaultdict(list)
        for directory, subdirectories, files in os.walk(os.path.join(self.root, "source")):
            subdirectories.sort()
            for file_name in sorted(files):
                if not file_name.endswith(SOURCE_SUFFIXES):
                    continue
                path     = os.path.relpath(os.path.join(directory, file_name), self.root)
                with open(os.path.join(self.root, path), encoding="utf-8", errors="replace") as source_file:
                    text = source_file.read()
                for match in RE_MODULE.finditer(text):
                    self.modules[match.group(1).lower()] = path
                self.uses [path] = {match.group(1).lower() for match in RE_USE.finditer(text)}
                self.words[path] = {word.lower() for word in RE_WORD.findall(clean_for_references(text))}
                for match in RE_BUILDER.finditer(text):
                    attributes = dict(re.findall(r'(\w+)="([^"]*)"', match.group(0)))
                    if "parameterName" in attributes and "class" in attributes:
                        self.aliases[attributes["parameterName"]] = attributes["class"]
                for block in RE_DIRECTIVE.findall(text):
                    root_tag = RE_ROOT_TAG.search(block)
                    if root_tag is None:
                        continue
                    tag = root_tag.group(1)
                    if tag == "functionClass":
                        name    = re.search(r"<name>\s*(\w+)\s*</name>"      , block)
                        default = re.search(r"<default>\s*(\w+)\s*</default>", block)
                        if name:
                            self.classes[name.group(1)] = {"file": path, "default": default.group(1) if default else None}
                    elif tag == "component":
                        component_class = re.search(r"<class>\s*(\w+)\s*</class>", block)
                        component_name  = re.search(r"<name>\s*(\w+)\s*</name>"  , block)
                        if component_class and component_name:
                            key = (component_class.group(1), component_name.group(1))
                            component_files[key].append(path)
                            self.components[key] = {"files": set(), "default": "<isDefault>true</isDefault>" in block}
                    else:
                        name = re.search(r'name="(\w+)"', block[:block.find(">") + 1])
                        if name:
                            candidates.append((path, tag, name.group(1)))
                    for function_path in re.findall(r"<functions>\s*([^<\s]+)\s*</functions>", block):
                        self.functions[path].add(os.path.join("source", function_path))
        self.class_of_lower = {name.lower(): name for name in self.classes}
        for name, record in self.classes.items():
            self.owner[record["file"]] = ("class", name)
        for path, tag, name in candidates:
            if tag in self.classes and name.lower().startswith(tag.lower()):
                key = name.lower()
                self.implementations[key] = {"class": tag, "name": name, "files": {path}}
                self.owner.setdefault(path, ("implementation", key))
        for key, paths in component_files.items():
            self.components[key]["files"].update(paths)
            for path in paths:
                self.owner.setdefault(path, ("component", key))
        # An implementation that lives in a directory of its own (as "_class.F90") owns the other files in that
        # directory that are not themselves implementations, as do files named in <functions> elements.
        for records, kind in ((self.implementations, "implementation"), (self.components, "component")):
            for key, record in records.items():
                for path in list(record["files"]):
                    extras = set(self.functions.get(path, set()))
                    if os.path.basename(path) == "_class.F90":
                        directory = os.path.dirname(path)
                        for file_name in os.listdir(os.path.join(self.root, directory)):
                            extras.add(os.path.join(directory, file_name))
                    for extra in extras:
                        if extra not in self.owner and os.path.isfile(os.path.join(self.root, extra)):
                            self.owner[extra] = (kind, key)
                            record["files"].add(extra)

    def implementation_for(self, parameter, value):
        """Return the implementation key selected by a parameter, or None if the parameter does not select one."""
        class_name = parameter if parameter in self.classes else self.aliases.get(parameter)
        if class_name is None:
            return None
        key = (class_name + capitalize_first(value)).lower()
        return key if key in self.implementations else None

    def component_for(self, parameter, value):
        if not parameter.startswith("component") or len(parameter) <= len("component"):
            return None
        key = (lower_first(parameter[len("component"):]), value)
        return key if key in self.components else None


def parameters_from_xml(path):
    """Parse a parameter file into an element tree."""
    parser = etree.XMLParser(remove_comments=True)
    return etree.parse(path, parser).getroot()


def parameters_from_hdf5(path):
    """Convert the Parameters group of a Galacticus output file into a parameter-file element tree.

    Parameters that took a default value are kept, marked with a ``defaulted`` attribute.
    """
    try:
        import h5py
    except ImportError:
        sys.exit("reading an HDF5 output needs the h5py module: pip install h5py")

    def decode(value):
        if isinstance(value, bytes):
            return value.decode()
        if hasattr(value, "shape") and value.shape != ():
            return " ".join(decode(element) for element in value)
        if hasattr(value, "item"):
            value = value.item()
            if isinstance(value, bytes):
                return value.decode()
        return str(value)

    def tag_of(name):
        return re.sub(r"\[.*\]$", "", name)

    def convert(group, element):
        defaulted = {name[:-len("{defaulted}")] for name in group.attrs if name.endswith("{defaulted}")}
        children  = {}
        for name, value in group.attrs.items():
            if name.endswith("{defaulted}"):
                continue
            child = etree.SubElement(element, tag_of(name), value=decode(value))
            if name in defaulted:
                child.set("defaulted", "true")
            children[name] = child
        for name, subgroup in group.items():
            if not isinstance(subgroup, h5py.Group):
                continue
            child = children.get(name)
            if child is None:
                child = etree.SubElement(element, tag_of(name))
            convert(subgroup, child)

    with h5py.File(path, "r") as output_file:
        if "Parameters" not in output_file:
            sys.exit(f'"{path}" has no Parameters group: is it a Galacticus output file?')
        root = etree.Element("parameters")
        convert(output_file["Parameters"], root)
    return root


def find_used_files(index, parameters, assume_defaults):
    """Return (selected, reached, notes): the files a model selects directly, those it reaches, and notes.

    "Selected" files implement a class implementation or component chosen by a parameter (or assumed to be
    chosen by default), or define a class that the model selects an implementation of. "Reached" files are
    the closure of the selected files under Fortran USE statements and references to implementation names
    (for example, an implementation that constructs a particular massDistribution internally).
    """
    selected_implementations = set()
    selected_components      = set()
    specified_classes        = set()
    specified_components     = set()
    for element in parameters.iter():
        if not isinstance(element.tag, str) or element.get("value") is None:
            continue
        for value in element.get("value").split():
            implementation = index.implementation_for(element.tag, value)
            if implementation is not None:
                selected_implementations.add(implementation)
                specified_classes.add(index.implementations[implementation]["class"])
            component = index.component_for(element.tag, value)
            if component is not None:
                selected_components.add(component)
                specified_components.add(component[0])
    # Components that are not specified take their default implementation.
    for (component_class, name), record in index.components.items():
        if record["default"] and component_class not in specified_components:
            selected_components.add((component_class, name))

    selected = set()
    for key in selected_implementations:
        selected.update(index.implementations[key]["files"])
        selected.add(index.classes[index.implementations[key]["class"]]["file"])
    for key in selected_components:
        selected.update(index.components[key]["files"])
    selected.add(os.path.join("source", "Galacticus.F90"))

    defaults_assumed = set()
    reached = set(selected)
    pending = list(selected)
    while pending:
        path = pending.pop()
        found = set()
        for module in index.uses.get(path, ()):
            if module in index.modules:
                found.add(index.modules[module])
        for word in index.words.get(path, ()):
            if word in index.implementations:
                found.update(index.implementations[word]["files"])
                found.add(index.classes[index.implementations[word]["class"]]["file"])
        found.update(index.functions.get(path, ()))
        # Without a record of the defaults the model used, assume that any class the model reaches and does not
        # specify takes its default implementation.
        owner = index.owner.get(path)
        if assume_defaults and owner is not None and owner[0] == "class":
            for class_name, record in index.classes.items():
                if record["file"] != path or class_name in specified_classes or record["default"] is None:
                    continue
                key = (class_name + capitalize_first(record["default"])).lower()
                if key in index.implementations:
                    defaults_assumed.add(index.implementations[key]["name"])
                    found.update(index.implementations[key]["files"])
        for new_path in found - reached:
            reached.add(new_path)
            pending.append(new_path)
    notes = {
        "implementations": sorted(index.implementations[key]["name"] for key in selected_implementations),
        "components"     : sorted(f"{name} ({component_class})" for component_class, name in selected_components),
        "defaults"       : sorted(defaults_assumed),
    }
    return selected, reached, notes


def classify_path(path, index, selected, reached):
    if path.startswith("source/"):
        if path in selected:
            return LEVEL_DIRECT
        if path in reached:
            return LEVEL_SHARED
        if path in index.uses or path in index.owner:
            return LEVEL_UNUSED
        # A file that does not exist in this tree (added, renamed or removed in the range): it is relevant if the
        # class it would belong to is one the model uses.
        directory = os.path.dirname(path)
        for used in selected:
            if os.path.dirname(used) == directory and os.path.basename(used) == "_class.F90":
                return LEVEL_SHARED
        return LEVEL_UNUSED
    if path == "Makefile" or path.startswith("scripts/build/") or path.startswith("python/Galacticus/Build"):
        return LEVEL_BUILD
    return LEVEL_NONE


def read_commits(base, target):
    log = git("log", "--no-merges", "--no-renames", "--format=%x00%H%x1f%h%x1f%ad%x1f%s", "--date=short",
              "--name-only", f"{base}..{target}")
    commits = []
    for record in log.split("\x00")[1:]:
        header, _, files = record.partition("\n")
        sha, short, date, subject = header.split("\x1f", 3)
        commits.append({"sha": sha, "short": short, "date": date, "subject": subject,
                        "files": [line for line in files.splitlines() if line.strip()]})
    return commits


def changes_default(sha, paths):
    """Return true if a commit edits a default value in the given paths.

    Lines that the commit removes in one place and adds in another (as when a file is moved) do not count.
    """
    diff    = git("show", "-U0", "--no-renames", "--format=", sha, "--", "source")
    removed = defaultdict(set)
    added   = defaultdict(set)
    path    = None
    for line in diff.splitlines():
        if line.startswith("+++ ") or line.startswith("--- "):
            if line[4:] != "/dev/null":
                path = line[6:]
            continue
        if RE_DEFAULT_EDIT.match(line):
            (added if line[0] == "+" else removed)[" ".join(line[1:].split())].add(path)
    relevant = set(paths)
    for text in set(added) ^ set(removed):
        if (added.get(text, set()) | removed.get(text, set())) & relevant:
            return True
    return False


def load_special_migrations(target):
    """Import the special migration functions from the target revision's parametersMigrate.py, if possible."""
    import importlib.util
    import tempfile
    text = git("show", f"{target}:scripts/aux/parametersMigrate.py", check=False)
    if not text:
        return {}
    sys.path.insert(0, os.path.join(REPOSITORY, "python"))
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "parametersMigrateTarget.py")
        with open(path, "w") as script:
            script.write(text)
        try:
            specification = importlib.util.spec_from_file_location("parametersMigrateTarget", path)
            module        = importlib.util.module_from_spec(specification)
            specification.loader.exec_module(module)
            return getattr(module, "SPECIAL_FUNCTIONS", {})
        except Exception:
            return {}


def find_migrations(parameters, base, target):
    """Return the migrations that would act on the given parameter file when it is migrated to the target.

    As parametersMigrate.py does, the migrations considered are those registered after the revision in the file's
    lastModified element, or, if the file has none that this repository knows, after the base revision.
    """
    text = git("show", f"{target}:scripts/aux/migrations.xml", check=False)
    if not text:
        return [], base
    start = base
    stamp = parameters.find("lastModified")
    if stamp is not None and stamp.get("revision"):
        if subprocess.run(["git", "cat-file", "-e", stamp.get("revision") + "^{commit}"], cwd=REPOSITORY,
                          capture_output=True).returncode == 0:
            start = stamp.get("revision")
    in_range = set(git("rev-list", f"{start}..{target}").split())
    migrations = etree.fromstring(text.encode())
    special    = load_special_migrations(target)
    results = []
    for migration in migrations.findall("migration"):
        commit = migration.get("commit")
        if commit not in in_range:
            continue
        actions = []
        for translation in migration.findall("translation"):
            if translation.get("function") is not None:
                function = special.get(translation.get("function"))
                if function is None:
                    actions.append(f"special migration {translation.get('function')} (could not be checked: it may apply)")
                    continue
                before = etree.tostring(parameters)
                trial  = etree.fromstring(before)
                try:
                    function(trial.getroottree(), trial, False)
                except Exception:
                    actions.append(f"special migration {translation.get('function')} (could not be checked: it may apply)")
                    continue
                if etree.tostring(trial) != before:
                    actions.append(f"special migration {translation.get('function')} changes your file")
                continue
            xpath = translation.get("xpath")
            try:
                matches = [element for element in parameters.xpath(xpath) if element.get("defaulted") is None]
            except etree.XPathError:
                actions.append(f"could not evaluate XPath {xpath}")
                continue
            if not matches:
                continue
            value = translation.find("value")
            if value is not None:
                old = value.get("old")
                hits = [element for element in matches
                        if old in (element.get("value") or "").split()
                        or any(old in (child.text or "").split() for child in element.findall("value"))]
                if hits:
                    actions.append(f"{xpath}: value {old} -> {value.get('new')} ({len(hits)} element(s))")
            elif translation.find("name") is not None:
                actions.append(f"{xpath}: renamed to {translation.find('name').get('new')} ({len(matches)} element(s))")
            elif translation.find("remove") is not None:
                actions.append(f"{xpath}: removed ({len(matches)} element(s))")
            elif translation.find("scale") is not None:
                scale = translation.find("scale")
                actions.append(f"{xpath}: value rescaled by {scale.get('factor')} ({len(matches)} element(s))")
        if actions:
            subject = git("log", "-1", "--format=%h %ad %s", "--date=short", commit, check=False).strip()
            results.append({"commit": commit, "subject": subject or commit, "actions": actions})
    return results, start


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--parameters", help="the model's parameter file (XML)")
    parser.add_argument("--output", help="the HDF5 output of a run of the model (more accurate: it records defaults)")
    parser.add_argument("--target", default="origin/master", help="the revision you might move to (default: origin/master)")
    parser.add_argument("--base", help="the revision you are on now (default: the merge-base of HEAD and the target)")
    parser.add_argument("--all-types", action="store_true",
                        help=f"also list commits of types {', '.join(sorted(TYPES_HIDDEN))}")
    parser.add_argument("--show-unused", action="store_true", help="also list commits that touch no code the model uses")
    parser.add_argument("--no-defaults", action="store_true",
                        help="with only a parameter file, do not assume that classes it does not specify take their defaults")
    options = parser.parse_args()
    if options.parameters is None and options.output is None:
        parser.error("give --parameters, --output, or both")

    base = options.base or git("merge-base", "HEAD", options.target).strip()
    base_label = options.base or f"merge-base of HEAD and {options.target}"

    index = SourceIndex(REPOSITORY)
    xml_parameters = parameters_from_xml(options.parameters) if options.parameters else None
    used_parameters = parameters_from_hdf5(options.output) if options.output else xml_parameters
    selected, reached, notes = find_used_files(index, used_parameters,
                                               assume_defaults=options.output is None and not options.no_defaults)

    commits = read_commits(base, options.target)
    groups = defaultdict(list)
    hidden = defaultdict(int)
    migration_commits = set()
    migrations, migrations_start = find_migrations(xml_parameters, base, options.target) if xml_parameters is not None else (None, None)
    if migrations:
        migration_commits = {migration["commit"] for migration in migrations}
    for commit in commits:
        levels = defaultdict(list)
        for path in commit["files"]:
            levels[classify_path(path, index, selected, reached)].append(path)
        level = min(levels) if levels else LEVEL_NONE
        type_match = RE_COMMIT_TYPE.match(commit["subject"])
        commit_type = type_match.group(1) if type_match else None
        commit["flags"] = []
        if type_match and type_match.group(3):
            commit["flags"].append("BREAKING")
        if commit["sha"] in migration_commits:
            commit["flags"].append("migrates your parameter file")
        if level in (LEVEL_DIRECT, LEVEL_SHARED) and changes_default(commit["sha"], levels[level]):
            commit["flags"].append("changes a default")
        commit["paths"] = levels[level]
        if commit_type in TYPES_HIDDEN and not options.all_types and not commit["flags"]:
            hidden[level] += 1
            continue
        groups[level].append(commit)

    print(f"Commits from {base_label} ({base[:12]}) to {options.target}: {len(commits)} (merges excluded)")
    print(f"Model: {options.output or options.parameters}")
    print(f"  {len(notes['implementations'])} implementations and {len(notes['components'])} components selected; "
          f"{len(selected)} files selected, {len(reached)} files reached in total.")
    if notes["defaults"]:
        print(f"  Assumed default implementations for {len(notes['defaults'])} classes the parameter file does not set "
              "(give --output for an exact list).")
    print()
    for level in sorted(LEVEL_NAMES):
        listed = len(groups[level])
        print(f"  {LEVEL_NAMES[level]}: {listed} listed, {hidden[level]} hidden ({'/'.join(sorted(TYPES_HIDDEN))})")
    print()

    print("== Parameter migrations that would change your parameter file ==")
    if migrations is not None:
        print(f"  (registered after {migrations_start[:12]}, {'the lastModified revision in your file' if migrations_start != base else 'the base revision'})")
    if migrations is None:
        print("  (give --parameters to check)")
    elif not migrations:
        print("  None.")
    else:
        for migration in migrations:
            print(f"  {migration['subject']}")
            for action in migration["actions"]:
                print(f"      {action}")
        print("  After moving, run: ./scripts/aux/parametersMigrate.py <old.xml> <new.xml>")
    print()

    shown = [LEVEL_DIRECT, LEVEL_SHARED, LEVEL_BUILD] + ([LEVEL_UNUSED, LEVEL_NONE] if options.show_unused else [])
    for level in shown:
        print(f"== {LEVEL_NAMES[level]} ==")
        if not groups[level]:
            print("  None.")
        for commit in groups[level]:
            flags = f"  [{', '.join(commit['flags'])}]" if commit["flags"] else ""
            print(f"  {commit['short']} {commit['date']} {commit['subject']}{flags}")
            if level in (LEVEL_DIRECT, LEVEL_SHARED):
                paths = commit["paths"]
                print(f"      {', '.join(paths[:4])}{' ...' if len(paths) > 4 else ''}")
        print()


REPOSITORY = os.environ.get("GALACTICUS_EXEC_PATH") or os.getcwd()

if __name__ == "__main__":
    main()
