"""Align changed `use` statements and variable declarations with the block around them.

Galacticus lays out runs of `use` statements, and of variable declarations, as tables. The whole-file formatters
(`Galacticus.Build.SourceTree.Parse`) impose one layout on every table in a file, so that using them on a small change rewrites
many lines which that change did not touch. The functions here instead format only the statements which contain a changed line:

* the columns of a block are read from its unchanged statements, and changed statements are placed in them. This keeps whatever
  layout the block has: for example, a column for `intent` which is left blank by declarations which have none;
* if something in a changed statement does not fit, its column is widened, and the rest of the block is shifted to match, by
  adding spaces only. Nothing outside of the block changes;
* a block with no unchanged statement has its columns made just wide enough for their content.

This works on the text of the file, not on the tree built by `Galacticus.Build.SourceTree`, since the positions at which things
were written are what matters. Statements which it can not split safely into columns (those with a comment, an initializer which
spans several lines, or a generic programming placeholder) are never rewritten, only shifted with their block.

Andrew Benson, Claude (2026)
"""

import re
import subprocess

# Code may be longer than documentation (which is wrapped at 132 columns), but must be readable on a monitor 1920 pixels wide:
# 240 columns at 8 pixels per character, less some for line numbers and a scroll bar.
LINE_LENGTH_MAX = 220

VARIABLES_PER_ROW_MAX = 2
SYMBOLS_PER_ROW_MAX = 4

# Continuation lines carry their leading ampersand this many columns in from the statement.
CONTINUATION_INDENT = 5

# Attributes whose columns differ by no more than this are taken to have been meant for the same column.
COLUMN_TOLERANCE = 3

# The most spaces to leave before the ampersand at the end of a line in order to line it up with those of other statements.
AMPERSAND_SLACK_MAX = 12

# The order in which attributes are written where the block does not show one.
ATTRIBUTE_ORDER = ("intent", "pointer", "allocatable", "dimension", "target", "optional", "parameter", "save", "value",
                   "public", "private")

_INTENT = {"in": "in   ", "out": "  out", "inout": "inout"}

_USE_RE = re.compile(
    r"^(?P<indent>\s*)(?P<sentinel>!\$ +)?use(?P<intrinsic>\s*,\s*intrinsic)?\s*(?:::|\s)\s*(?P<module>\w+)"
    r"\s*(?:,\s*only\s*:(?P<symbols>.*))?$", re.IGNORECASE | re.DOTALL)
_INTRINSIC_RE = re.compile(
    r"^(?P<indent>\s*)(?P<sentinel>!\$ +)?(?P<intrinsic>integer|logical|double\s+precision|double\s+complex|real|complex"
    r"|character|type|class|procedure|generic|final)\b", re.IGNORECASE)


class _Token:
    """Some text in a row of the table, the column (counted from zero) it was written in, and the table column it is in."""

    def __init__(self, key, text, position=None):
        self.key = key
        self.text = text
        self.position = position


class _Statement:
    """A statement: its first line (counted from zero) and lines, and whether and how it may be laid out."""

    def __init__(self, first, lines, changed):
        self.first = first
        self.lines = lines
        self.changed = changed
        self.rows = None            # A list of lists of `_Token`, one for each line, or `None` if it can not be split.
        self.start = 0              # Column of the first word, after any OpenMP sentinel.
        self.indent = 0             # Column of the statement, or of its sentinel.
        self.sentinel = False
        self.follows = False        # Whether it starts a run, with just comments and the like since the previous one.


# ----------------------------------------------------------------------------------------------------------------- scanning


def _blank_strings(line):
    """Replace the content of strings by underscores, and say where a trailing comment starts (or return `None`)."""
    result = []
    quote = None
    for index, character in enumerate(line):
        if quote:
            result.append("_")
            if character == quote:
                quote = None
        elif character in "\"'":
            quote = character
            result.append("_")
        elif character == "!" and not (line[:index].strip() == "" and line[index:index + 3] == "!$ "):
            return "".join(result) + " " * (len(line) - index), index
        else:
            result.append(character)
    return "".join(result), None


def _split(text):
    """Split `text` at commas outside any brackets, giving (start, end) pairs."""
    depth = 0
    start = 0
    parts = []
    for index, character in enumerate(text):
        if character in "([":
            depth += 1
        elif character in ")]":
            depth -= 1
        elif character == "," and depth == 0:
            parts.append((start, index))
            start = index + 1
    parts.append((start, len(text)))
    return parts


def _find_top(text, pattern, start=0):
    """Position of the first match of `pattern` outside any brackets, at or after `start`, or `None`."""
    depth = 0
    for index, character in enumerate(text):
        if character in "([":
            depth += 1
        elif character in ")]":
            depth -= 1
        elif depth == 0 and index >= start and re.match(pattern, text[index:]):
            return index
    return None


def _close(text, opening):
    """Position of the bracket which closes the one at `opening`, or `None`."""
    depth = 0
    for index in range(opening, len(text)):
        if text[index] == "(":
            depth += 1
        elif text[index] == ")":
            depth -= 1
            if depth == 0:
                return index
    return None


def _stripped(text, start, end):
    """The text between two positions without surrounding spaces, and the position at which it starts."""
    part = text[start:end]
    return part.strip(), start + len(part) - len(part.lstrip())


def _continuation_rows(statement, blanks, head_start):
    """Split off the ampersands of a statement, giving (text, start, end, lead, amp) for each of its lines."""
    rows = []
    for number, blank in enumerate(blanks):
        end = len(blank.rstrip())
        ampersand = None
        if number < len(blanks) - 1:
            if not blank.rstrip().endswith("&"):
                return None
            ampersand = end - 1
            end = ampersand
        lead = None
        start = head_start
        if number > 0:
            match = re.match(r"\s*(!\$ *)?&", blank)
            if not match:
                return None
            lead = match.end() - 1
            start = match.end()
        rows.append((statement.lines[number], start, end, lead, ampersand))
    return rows


def _split_list(rows, blanks, first, initializers):
    """Split a list of variables or symbols which may span lines into rows of tokens. `None` if an item spans lines."""
    result = []
    for number, (text, start, end, _, ampersand) in enumerate(rows):
        start = first if number == 0 else start
        row = []
        parts = _split(blanks[number][start:end])
        for column, (left, right) in enumerate(parts):
            item, position = _stripped(text, start + left, start + right)
            last = column == len(parts) - 1
            if not item:
                # Only the end of a line which is continued may be empty.
                if last and ampersand is not None and column > 0:
                    break
                return None
            if last and ampersand is not None:
                return None
            if last and number < len(rows) - 1:
                return None
            blank = blanks[number][position:position + len(item)]
            equals = _find_top(blank, r"=(?!=)") if initializers else None
            if equals is None:
                row.append(_Token("N%d" % column, item, position))
            else:
                arrow = blank[equals:equals + 2] == "=>"
                row.append(_Token("N%d" % column, item[:equals].rstrip(), position))
                value, value_position = _stripped(text, position + equals + (2 if arrow else 1), position + len(item))
                row.append(_Token("E%d" % column, (" => " if arrow else "=") + value, position + equals - (1 if arrow else 0)))
                if arrow and blank[equals - 1:equals] != " ":
                    row[-1].position = None
            if not last:
                row.append(_Token("C%d" % column, ",", start + right))
        if ampersand is not None:
            row.append(_Token("&", "&", ampersand))
        result.append(row)
    return result


def _parse_use(statement, blanks):
    match = _USE_RE.match(blanks[0].rstrip().rstrip("&"))
    if not match:
        return False
    statement.indent = len(match["indent"])
    statement.sentinel = bool(match["sentinel"])
    statement.start = statement.indent + (len(match["sentinel"]) if match["sentinel"] else 0)
    rows = _continuation_rows(statement, blanks, 0)
    if rows is None:
        return True
    head = []
    if match["intrinsic"]:
        head.append(_Token("I", ", intrinsic", match.start("intrinsic") + len(match["intrinsic"]) - len(match["intrinsic"].lstrip())))
    colons = blanks[0].find("::")
    head.append(_Token("D", "::", colons if 0 <= colons < match.start("module") else None))
    head.append(_Token("M", statement.lines[0][match.start("module"):match.end("module")], match.start("module")))
    if match["symbols"] is None:
        statement.rows = [head] if len(rows) == 1 else None
        return True
    comma = blanks[0].index(",", match.end("module"))
    head.append(_Token("O", ", only :", comma))
    lists = _split_list(rows, blanks, match.start("symbols"), False)
    if lists is not None:
        lists[0] = head + lists[0]
        statement.rows = lists
    return True


def _parse_declaration(statement, blanks):
    match = _INTRINSIC_RE.match(blanks[0])
    colons = _find_top(blanks[0], "::") if match else None
    if colons is None:
        return False
    text = statement.lines[0]
    intrinsic = re.sub(r"\s+", " ", match["intrinsic"])
    statement.indent = len(match["indent"])
    statement.sentinel = bool(match["sentinel"])
    statement.start = statement.indent + (len(match["sentinel"]) if match["sentinel"] else 0)
    head = [_Token("T", intrinsic, match.start("intrinsic"))]
    position = match.end()
    opening = re.match(r"\s*\(", blanks[0][position:])
    if opening:
        left = position + opening.end() - 1
        right = _close(blanks[0], left)
        if right is None:
            return False
        head += [_Token("P", "(" + text[left + 1:right].strip(), left), _Token("Q", ")", right)]
        position = right + 1
    elif intrinsic.lower() in ("type", "class"):
        return False                # The definition of a derived type.
    rest = blanks[0][position:colons]
    if rest.strip():
        if not rest.lstrip().startswith(","):
            return False
        for left, right in _split(rest)[1:]:
            attribute, _ = _stripped(text, position + left, position + right)
            head.append(_Token("A", ", " + _normalize_attribute(attribute), position + left - 1))
    head.append(_Token("D", "::", colons))
    rows = _continuation_rows(statement, blanks, 0)
    if rows is None:
        return True
    lists = _split_list(rows, blanks, colons + 2, True)
    if lists is not None:
        if intrinsic.lower() == "final" and len(lists) == 1:
            # A finalizer is lined up with the targets of any type-bound procedures beside it.
            lists[0][0].key = "F"
        lists[0] = head + lists[0]
        statement.rows = lists
    return True


def _attribute_name(attribute):
    return re.sub(r"\(.*", "", attribute.lstrip(", "), flags=re.DOTALL).strip().lower()


def _normalize_attribute(attribute):
    """Pad the argument of `intent`. Padding within `dimension` is left as it is: it shows which indices arrays share."""
    match = re.match(r"intent\s*\(\s*(\w+)\s*\)$", attribute, re.IGNORECASE)
    return "intent(" + _INTENT[match[1].lower()] + ")" if match and match[1].lower() in _INTENT else attribute


def find_blocks(lines, changed, kind):
    """Find the blocks of `use` statements (`kind` is "use") or declarations ("declaration") in a file.

    `lines` have no line ends, and `changed` is a set of line numbers counted from one, or `None` if every line is changed. A block
    may contain comments, preprocessor directives and blank lines (see `_join`), but not embedded directives or documentation."""
    parse = _parse_use if kind == "use" else _parse_declaration
    blocks = []
    block = []
    separated = False
    embedded = False
    index = 0
    while index < len(lines):
        line = lines[index]
        if embedded or re.match(r"\s*!!(\[|\{)", line):
            embedded = not re.match(r"\s*!!(\]|\})", line)
            if block:
                blocks.append(block)
                block = []
            index += 1
            continue
        if not line.strip() or line.startswith("#") or re.match(r"\s*!(?!\$ )", line):
            separated = True
            index += 1
            continue
        last = index
        blanks = []
        comment = False
        while True:
            blank, start = _blank_strings(lines[last])
            blanks.append(blank)
            comment = comment or start is not None
            if not blank.rstrip().endswith("&") or last + 1 >= len(lines):
                break
            last += 1
        numbers = range(index + 1, last + 2)
        statement = _Statement(index, lines[index:last + 1], changed is None or not changed.isdisjoint(numbers))
        if parse(statement, blanks):
            if comment or "¦" in "".join(statement.lines):
                statement.changed = False
            if block and separated:
                blocks.append(block)
                block = []
                statement.follows = True
            separated = False
            block.append(statement)
        elif block:
            blocks.append(block)
            block = []
        index = last + 1
    if block:
        blocks.append(block)
    return _join(blocks)


def _join(blocks):
    """Join runs of statements separated only by comments and the like, unless their unchanged statements are laid out
    differently. One run often is aligned separately from the next."""
    result = []
    layouts = []
    for block in blocks:
        layout = {}
        for key in ("D", "O", "C0"):
            layout[key] = _mode([token.position for statement in block if statement.rows is not None and not statement.changed
                                 for row in statement.rows for token in row if token.key == key])
        if block[0].follows and all(layouts[-1][key] is None or layout[key] in (None, layouts[-1][key]) for key in layout):
            result[-1] += block
            layouts[-1] = {key: layout[key] if layouts[-1][key] is None else layouts[-1][key] for key in layout}
        else:
            result.append(block)
            layouts.append(layout)
    return result


# ------------------------------------------------------------------------------------------------------------------- layout


def _mode(values):
    """The most common value, and the largest of those if there are several. `None` if there are none."""
    values = [value for value in values if value is not None]
    return max(set(values), key=lambda value: (values.count(value), value)) if values else None


def _assign_attribute_columns(statements, reference):
    """Give each attribute the key of a column, following the columns used by the `reference` statements.

    Without usable columns to follow, attributes are put in the canonical order, and the first of each statement goes in the first
    column, and so on."""
    def attributes(statement):
        return [token for token in statement.rows[0] if token.key == "A"]

    clusters = []
    for position in sorted({token.position for statement in reference for token in attributes(statement)}):
        if clusters and position - clusters[-1][-1] <= COLUMN_TOLERANCE:
            clusters[-1].append(position)
        else:
            clusters.append([position])
    column_of = {position: number for number, cluster in enumerate(clusters) for position in cluster}
    names = [set() for _ in clusters]
    plan = {}
    for statement in reference:
        columns = [column_of[token.position] for token in attributes(statement)]
        if len(set(columns)) < len(columns):
            clusters = []
            break
        for token, column in zip(attributes(statement), columns):
            names[column].add(_attribute_name(token.text))
        plan[id(statement)] = columns
    rank = {name: number for number, name in enumerate(ATTRIBUTE_ORDER)}

    def place(tokens):
        """Columns for the attributes of a statement which is not a reference: where the block has put each kind before, else
        the first free column after the last one used."""
        choice = {}
        for token in tokens:
            known = [column for column, kinds in enumerate(names) if _attribute_name(token.text) in kinds]
            if known:
                choice[id(token)] = known[0] if len(known) == 1 else max(
                    known, key=lambda column: (-abs(clusters[column][0] - token.position), -column))
        if len(set(choice.values())) < len(choice):
            choice = {}
        ordered = sorted(tokens, key=lambda token: rank.get(_attribute_name(token.text), len(rank)))
        result = []
        previous = -1
        known_order = [token for token in tokens if id(token) in choice]
        known_order.sort(key=lambda token: choice[id(token)])
        remaining = [token for token in ordered if id(token) not in choice]
        for token in known_order:
            column = choice[id(token)]
            while remaining and rank.get(_attribute_name(remaining[0].text), len(rank)) < rank.get(
                    _attribute_name(token.text), len(rank)) and previous + 1 < column:
                previous += 1
                result.append((previous, remaining.pop(0)))
            result.append((column, token))
            previous = column
        for token in remaining:
            previous += 1
            result.append((previous, token))
        return result

    for statement in statements:
        tokens = attributes(statement)
        if not tokens:
            continue
        if not clusters:
            ordered = (sorted(tokens, key=lambda token: rank.get(_attribute_name(token.text), len(rank)))
                       if statement.changed else tokens)
            placed = list(enumerate(ordered))
        elif id(statement) in plan:
            placed = list(zip(plan[id(statement)], tokens))
        else:
            placed = place(tokens)
        first = statement.rows[0].index(tokens[0])
        for column, token in placed:
            token.key = "S%02d" % column
        statement.rows[0][first:first + len(tokens)] = [token for _, token in placed]


def _reflow(statement, per_row):
    """Lay the list of a statement out again with `per_row` items in each row."""
    first = next(index for index, token in enumerate(statement.rows[0]) if token.key[0] in "NF")
    head = statement.rows[0][:first]
    items = []
    for number, row in enumerate(statement.rows):
        for token in row[first:] if number == 0 else row:
            if token.key[0] in "NF":
                items.append([token])
            elif token.key[0] == "E":
                items[-1].append(token)
    rows = []
    for start in range(0, len(items), per_row):
        row = []
        for column, item in enumerate(items[start:start + per_row]):
            for token in item:
                token.key = token.key[0] + (str(column) if token.key[0] != "F" else "")
                row.append(token)
            if start + column < len(items) - 1:
                row.append(_Token("C%d" % column, ","))
        if start + per_row < len(items):
            row.append(_Token("&", "&"))
        rows.append(row)
    rows[0] = head + rows[0]
    statement.rows = rows


def _per_row(statement):
    return max(sum(token.key[0] in "NF" for token in row) for row in statement.rows)


def _sort_symbols(statement):
    """Sort the symbols of a `use` statement, keeping the number in each row (up to the maximum)."""
    symbols = [token for row in statement.rows for token in row if token.key[0] == "N"]
    ordered = sorted(token.text for token in symbols)
    if [token.text for token in symbols] != ordered:
        for token, text in zip(symbols, ordered):
            token.text = text
        return True
    return False


def _column_order(key):
    """Columns from left to right."""
    fixed = {"T": 0, "P": 1, "Q": 2, "I": 3, "D": 5, "M": 6, "O": 7, "F": 8, "&": 99}
    if key in fixed:
        return (fixed[key], 0, 0)
    if key[0] == "S":
        return (4, int(key[1:]), 0)
    return (10, int(key[1:]), "NEC".index(key[0]))


# Spaces before the text of a column.
_GAP = {"D": 1, "M": 1, "F": 1, "N": 1, "&": 1}


def _solve(statements, reference, kind, indent, sentinel_any):
    """Find the column of every token. Returns the new position of each (keyed by `id`), and how far to shift anything else that
    is to the right of the `::` on lines which were not split into tokens."""
    rows = []
    for statement in statements:
        if statement.rows is None:
            continue
        for number, row in enumerate(statement.rows):
            rows.append((statement, number, row))
    keys = sorted({token.key for _, _, row in rows for token in row}, key=_column_order)
    if "F" in keys:
        # Finalizers go under the targets of type-bound procedures, or else are treated as any other name.
        arrow = any(token.key == "E0" and token.text.startswith(" => ") for _, _, row in rows for token in row)
        for _, _, row in rows:
            for token in row:
                if token.key == "F":
                    token.key = "E0" if arrow else "N0"
                    token.text = ("    " if arrow else "") + token.text.strip()
                    token.position = token.position - 4 if arrow and token.position is not None else token.position
        keys = sorted({token.key for _, _, row in rows for token in row}, key=_column_order)
    ends = {}
    moved = {}
    new = {}
    columns = {}
    for statement, number, row in rows:
        if statement.changed:
            if number > 0:
                end = indent + CONTINUATION_INDENT + 1
            elif kind == "use":
                end = indent + (3 if statement.sentinel else 0) + 3
            else:
                end = indent + (3 if sentinel_any else 0)
        else:
            end = len(re.match(r"\s*(!\$ *)?(&|use)?", statement.lines[number], re.IGNORECASE)[0])
        ends[id(row)] = end
    shift = 0
    shift_names = 0
    for key in keys:
        here = [(statement, row, token) for statement, _, row in rows for token in row if token.key == key]
        gap = _GAP.get(key[0], 0)
        base = base_before = _mode([token.position for statement, _, token in here if id(statement) in reference])
        if key[0] == "N" and base is not None:
            # An item always starts right after the `::`, `only :` or comma to its left, even if others in the block do not.
            left = "C%d" % (int(key[1:]) - 1) if key != "N0" else "O" if "O" in columns else "D"
            if left in columns:
                base = columns[left] + {"C": 1, "O": 8, "D": 2}[left[0]] + gap - shift
                base_before = None
        needed = max([ends[id(row)] + gap for statement, row, _ in here if statement.changed], default=None)
        if base is None:
            # A column which only changed statements have. It must clear everything to its left. An `=` need not clear the names
            # which have no initializer, if the block has a layout to be disturbed.
            clear = [needed]
            if key[0] != "E" or not reference:
                clear += [ends[id(row)] + gap for statement, number, row in rows
                          if (number == 0 or key[0] in "NEC&") and (key[0] not in "EC&" or any(
                              token.key == "N" + (key[1:] if key != "&" else "0") for token in row))
                          and not (key == "&" and row[-1].key != "&")]
            # If only unchanged statements have it, and write it with no space before (e.g. `x=> null()`), they just keep it there.
            column = max([value for value in clear if value is not None] or [ends[id(row)] for _, row, _ in here])
        else:
            shift = max(shift, needed - base if needed is not None else 0)
            column = base + shift
        # Don't line an ampersand up with the rest of the block if that would leave it far from what it follows.
        tight = {}
        if key == "&":
            for statement, row, _ in here:
                tight[id(statement)] = max(tight.get(id(statement), 0), ends[id(row)] + gap)
        for statement, row, token in here:
            if statement.changed:
                new[id(token)] = column
                if key == "&" and column - tight[id(statement)] > AMPERSAND_SLACK_MAX:
                    new[id(token)] = tight[id(statement)]
            elif token.position is None:
                new[id(token)] = ends[id(row)]
            else:
                # Something which was in its column stays in it. Anything else just moves with whatever is to its left.
                moved[id(row)] = max(column - token.position if token.position == base_before else 0, moved.get(id(row), 0))
                if key == "N0" and row is not statement.rows[0]:
                    # There is nothing to the left on a continuation line: it moves with the first line of its statement.
                    moved[id(row)] = moved.get(id(statement.rows[0]), 0)
                new[id(token)] = token.position + moved[id(row)]
            ends[id(row)] = new[id(token)] + len(token.text)
        columns[key] = column
        if key == "D":
            shift_names = shift
    return new, shift_names


def _render(statement, new, shift_names, indent, sentinel_any, kind):
    """The lines of a statement, in their new positions."""
    if statement.rows is None:
        result = []
        for number, line in enumerate(statement.lines):
            # The list starts after the `::`, or after the `&` of a line which continues the statement.
            blank, _ = _blank_strings(line)
            match = re.match(r"\s*(!\$ *)?&", line) if number else None
            at = match.end() if match else (0 if number else _find_top(blank, "::") or 0)
            result.append(line[:at] + " " * shift_names + line[at:] if at else line)
        return result
    lines = []
    for number, row in enumerate(statement.rows):
        if not statement.changed:
            # Insert spaces, leaving everything else as it was written.
            line = statement.lines[number]
            added = 0
            for token in row:
                if token.position is None:
                    continue
                extra = new[id(token)] - token.position - added
                if extra > 0:
                    # Any spaces which start the text of a token stand for what is before it, which for a finalizer is the `::`.
                    at = token.position + added + len(token.text) - len(token.text.lstrip())
                    line = line[:at] + " " * extra + line[at:]
                    added += extra
            lines.append(line)
            continue
        if number > 0:
            line = " " * indent + ("!$ " if statement.sentinel else "")
            line = line.ljust(indent + CONTINUATION_INDENT) + "&"
        else:
            line = " " * indent + ("!$ " if statement.sentinel else "   " if sentinel_any and kind != "use" else "")
            line += "use" if kind == "use" else ""
        for token in row:
            line = line.ljust(new[id(token)]) + token.text
        lines.append(line.rstrip())
    return lines


def _format_block(block, kind):
    """Format the changed statements of a block in place, setting their `lines`."""
    targets = [statement for statement in block if statement.changed and statement.rows is not None]
    if not targets:
        return
    for statement in block:
        statement.changed = statement.changed and statement.rows is not None
    split = [statement for statement in block if statement.rows is not None]
    references = [statement for statement in split if not statement.changed]
    if kind == "declaration":
        # A block which is all new shows a layout only if it was written as a table, if not quite an aligned one.
        colons = [token.position for statement in targets for token in statement.rows[0] if token.key == "D"]
        tabular = max(colons) - min(colons) <= COLUMN_TOLERANCE
        _assign_attribute_columns(split, references or (targets if tabular else []))
    per_row_max = SYMBOLS_PER_ROW_MAX if kind == "use" else VARIABLES_PER_ROW_MAX
    indent = _mode([statement.indent for statement in (references or targets)])
    sentinel_any = any(statement.sentinel for statement in block)
    if kind != "use" and sentinel_any:
        indent = min(statement.indent for statement in block)
    for statement in targets:
        if not any(token.key[0] == "N" for token in statement.rows[0]):
            continue
        count = _per_row(statement)
        if kind == "declaration" and len(statement.rows) > 1:
            # Someone chose how to split this one.
            continue
        if (kind == "use" and _sort_symbols(statement)) or count > per_row_max:
            _reflow(statement, min(count, per_row_max))
    reference = {id(statement) for statement in references}
    while True:
        new, shift_names = _solve(split, reference, kind, indent, sentinel_any)
        rendered = {id(statement): _render(statement, new, shift_names, indent, sentinel_any, kind) for statement in block}
        # Use fewer columns for any statement which is too long, unless it is too long with just one.
        long = [statement for statement in targets if _per_row(statement) > 1
                and max(map(len, rendered[id(statement)])) > LINE_LENGTH_MAX]
        if not long:
            break
        for statement in long:
            _reflow(statement, _per_row(statement) - 1)
    for statement in block:
        statement.lines = rendered[id(statement)]


def _content(lines, kind):
    """What a statement says, regardless of how it is laid out and (where it has no meaning) of order."""
    blanks = []
    for line in lines:
        if blanks:
            line = re.sub(r"^\s*(!\$ *)?&", "", line)
        blanks.append(re.sub(r"&\s*$", "", line))
    text = re.sub(r"\s+", "", "".join(blanks))
    if kind == "use":
        head, only, symbols = text.partition("only:")
        return head.replace("::", ""), only, sorted(symbols.split(","))
    at = _find_top(text, "::")
    return sorted(text[left:right] for left, right in _split(text[:at])), text[at:]


def format_text(text, changed, kind):
    """Return `text` with the changed `use` statements or declarations aligned. See `find_blocks` for the arguments."""
    lines = text.split("\n")
    result = []
    done = 0
    for block in find_blocks(lines, changed, kind):
        before = [(statement.first, statement.lines, len(statement.lines)) for statement in block]
        _format_block(block, kind)
        for (first, old, count), statement in zip(before, block):
            if _content(old, kind) != _content(statement.lines, kind):
                raise ValueError("formatting would change the statement at line {}".format(first + 1))
            result += lines[done:first] + statement.lines
            done = first + count
    return "\n".join(result + lines[done:])


# ------------------------------------------------------------------------------------------------------------ changed lines


def changed_lines(path, base):
    """The numbers, counted from one, of the lines of a file which differ from the merge base of `base` and `HEAD`.

    Uncommitted changes are included. Lines which differ only in their spacing are not, so that a block which was already realigned
    shows its new layout. Returns `None`, meaning every line, for a file which git does not track."""
    import os

    directory, name = os.path.split(os.path.abspath(path))

    def git(*arguments):
        return subprocess.run(["git", "-C", directory, *arguments], check=True, capture_output=True, text=True,
                              errors="replace").stdout

    if not git("ls-files", "--", name).strip():
        return None
    merge_base = git("merge-base", base, "HEAD").strip()
    changed = set()
    for line in git("diff", "--ignore-all-space", "--unified=0", "--no-color", "--no-ext-diff", merge_base, "--", name).splitlines():
        match = re.match(r"@@ -\S+ \+(\d+)(?:,(\d+))? @@", line)
        if match:
            changed.update(range(int(match[1]), int(match[1]) + int(match[2] or 1)))
    return changed
