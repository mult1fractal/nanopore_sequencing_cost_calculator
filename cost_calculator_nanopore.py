#!/usr/bin/env python3
"""
Nanopore Sequencing Cost Calculator
====================================

Interactive tool to calculate Nanopore sequencing costs per run, per sample,
and total project cost.  Reads a price CSV with a `type` column (Run/Sample)
to automatically classify each consumable.

Output:
  • Cost-per-run and cost-per-sample breakdown
  • Kit calculator (how many kits to buy)
  • PDF with barcoding curve and project cost scaling plots
  • Price update mode to keep the CSV current

Usage
-----
  python cost_calculator_nanopore.py [--csv path/to/prices.csv] [--output graph.pdf]

Menu
----
  (B)erechnen  –  Kosten berechnen
  (P)reise aktualisieren  –  Preise in der CSV bearbeiten
  (E)nde

Input CSV format (German decimal commas, comma-delimited)
---------------------------------------------------------
  Columns: Kitname, type (Run/Sample), Anzahl, Anzahl Reaktionen,
           Typ (= product code), Kosten, Kosten/Reaktion,
           kosten inkl. MwST, link

  type = Run    → cost is per sequencing run
  type = Sample → cost is per sample

  Sections:
    • DNA/RNA iso
    • Sequencing consumables (Nanopore)
    • Sequencing consumables (Illumina)
    • Storage

Dependencies
------------
  • Python >= 3.8
  • matplotlib  (optional – graphs skip if missing)
  • tabulate    (optional – plain-text fallback is used)

Examples
--------
  python cost_calculator_nanopore.py
  python cost_calculator_nanopore.py --csv meine_preise.csv --output my_plots.pdf
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import sys
from dataclasses import dataclass
from datetime import date
from typing import Any, Dict, List, Optional, Tuple

# ---------------------------------------------------------------------------
#  Constants
# ---------------------------------------------------------------------------

# CSV column layout (after migration):
#   DNA/RNA iso and Nanopore sections:
#     0: name  1: anzahl  2: reactions  3: product_code  4: cost_type
#     5: price  6: price/rxn  7: price_incl  8: link
_COL_NAME = 0
_COL_ANZAHL = 1
_COL_RXNS = 2
_COL_CODE = 3
_COL_TYPE = 4
_COL_PRICE = 5
_COL_PRICE_PER_RXN = 6
_COL_PRICE_INCL = 7
_COL_LINK = 8

# Storage section layout:
#     0: name/empty  1: size  2: unit  3: cost_type  4: price  5: price_incl  6: shop  7: link
_STORAGE_COL_NAME = 0
_STORAGE_COL_SIZE = 1
_STORAGE_COL_UNIT = 2
_STORAGE_COL_TYPE = 3
_STORAGE_COL_PRICE = 4
_STORAGE_COL_PRICE_INCL = 5
_STORAGE_COL_SHOP = 6
_STORAGE_COL_LINK = 7

# Cost type labels for display
COST_TYPE_LABEL = {"Run": "pro Run", "Sample": "pro Probe", "onetime": "einmalig"}

# Mapping from CSV type to internal cost_type
COST_TYPE_MAP = {"Run": "fixed", "Sample": "variable", "onetime": "onetime"}

# ---------------------------------------------------------------------------
#  Data classes
# ---------------------------------------------------------------------------

@dataclass
class Consumable:
    name: str
    section: str
    anzahl: int
    reactions: int
    product_code: str
    cost_type_csv: str           # raw value from CSV: Run/Sample/onetime
    price: float
    price_incl: float
    link: str

    @property
    def price_per_reaction(self) -> float:
        if self.reactions > 0:
            return self.price / self.reactions
        return self.price

    @property
    def price_per_reaction_incl(self) -> float:
        if self.reactions > 0:
            return self.price_incl / self.reactions
        return self.price_incl


@dataclass
class Selection:
    consumable: Consumable
    cost_type: str               # internal: 'fixed' / 'variable' / 'onetime'
    qty: float = 0


@dataclass
class SimpleRow:
    name: str
    cost_type: str
    per_run: float = 0.0
    per_sample: float = 0.0
    per_run_incl: float = 0.0
    per_sample_incl: float = 0.0


@dataclass
class KitRow:
    name: str
    cost_type: str
    rxns_per_kit: int
    needed: int
    kits_to_buy: int
    price_per_kit: float
    total_excl: float
    total_incl: float


# ---------------------------------------------------------------------------
#  German number helpers
# ---------------------------------------------------------------------------

def parse_de(value: str) -> float:
    """Parse '1.234,56' or '334,9' to float."""
    value = value.strip()
    if not value:
        return 0.0
    value = re.sub(r'[€$£¥\s]', '', value)
    if ',' in value:
        value = value.replace('.', '')
        value = value.replace(',', '.')
    return float(value)


def fmt_de(value: float, decimals: int = 2) -> str:
    """Format float to German: 1234.56 -> '1.234,56'."""
    if math.isnan(value) or math.isinf(value):
        return "–"
    negative = value < 0
    value = abs(value)
    fmt = f"{{:.{decimals}f}}".format(value)
    integer_part, _, frac_part = fmt.partition(".")
    groups = []
    while integer_part:
        groups.append(integer_part[-3:])
        integer_part = integer_part[:-3]
    integer_part = ".".join(reversed(groups)) if groups else "0"
    result = f"{integer_part},{frac_part}"
    return f"-{result}" if negative else result


def fmt_eur(value: float, decimals: int = 2) -> str:
    return f"{fmt_de(value, decimals)}\u202f€"


def _clean(val: str) -> str:
    return val.strip().strip('\ufeff').strip('\u200e').strip('\u200f')


# ---------------------------------------------------------------------------
#  CSV parsing
# ---------------------------------------------------------------------------

def _is_section_header(val: str) -> bool:
    v = _clean(val).lower()
    for kw in ["dna/rna iso", "sequencing consumables", "storage"]:
        if kw in v:
            return True
    return False


def _is_empty_row(row: List[str]) -> bool:
    return all(_clean(c) == "" for c in row)


def _is_data_header(row: List[str]) -> bool:
    first = _clean(row[0]).lower()
    return first in ("kitname", "kit name", "spalte 1")


def parse_csv(filepath: str) -> Tuple[List[Consumable], float, int]:
    """Parse CSV and return (consumables, vat_rate, default_samples)."""
    csv.field_size_limit(10 * 1024 * 1024)

    with open(filepath, newline="", encoding="utf-8-sig") as fh:
        reader = csv.reader(fh)
        rows = [[_clean(c) for c in row] for row in reader]

    vat_rate = 0.19
    default_samples = 0
    consumables: List[Consumable] = []
    current_section = ""

    for i, row in enumerate(rows):
        if _is_empty_row(row):
            continue
        first = row[0] if row else ""

        # Parameters in early rows
        if i < 10:
            fl = first.lower()
            if fl.startswith("mwst") or fl.startswith("mws t"):
                if len(row) > 1 and row[1]:
                    try:
                        vat_rate = parse_de(row[1])
                    except ValueError:
                        pass
                    continue
            if fl.startswith("probenanzahl"):
                if len(row) > 3 and row[3]:
                    try:
                        default_samples = int(parse_de(row[3]))
                    except ValueError:
                        pass
                    continue

        # Section header
        if _is_section_header(first):
            current_section = first
            continue

        # Data header row
        if _is_data_header(row):
            continue

        # Data rows – only from sections we care about
        if current_section and "storage" not in current_section.lower() \
                and "sequencing key" not in first.lower():
            name = row[_COL_NAME] if len(row) > _COL_NAME else ""
            if not name or _is_empty_row(row):
                continue

            try:
                anzahl = int(parse_de(row[_COL_ANZAHL])) if len(row) > _COL_ANZAHL and row[_COL_ANZAHL] else 1
            except ValueError:
                anzahl = 1

            try:
                reactions = int(parse_de(row[_COL_RXNS])) if len(row) > _COL_RXNS and row[_COL_RXNS] else 0
            except ValueError:
                reactions = 0

            product_code = row[_COL_CODE] if len(row) > _COL_CODE else ""
            cost_type_csv = row[_COL_TYPE] if len(row) > _COL_TYPE else "Sample"

            try:
                price = parse_de(row[_COL_PRICE]) if len(row) > _COL_PRICE and row[_COL_PRICE] else 0.0
            except ValueError:
                price = 0.0

            price_incl = 0.0
            if len(row) > _COL_PRICE_INCL and row[_COL_PRICE_INCL]:
                try:
                    price_incl = parse_de(row[_COL_PRICE_INCL])
                except ValueError:
                    pass
            if price_incl == 0.0 and len(row) > _COL_PRICE_PER_RXN and row[_COL_PRICE_PER_RXN]:
                try:
                    price_incl = parse_de(row[_COL_PRICE_PER_RXN]) * anzahl
                except ValueError:
                    pass

            link = row[_COL_LINK] if len(row) > _COL_LINK else ""

            if price == 0.0 and price_incl == 0.0:
                continue

            consumables.append(Consumable(
                name=name,
                section=current_section,
                anzahl=anzahl,
                reactions=reactions,
                product_code=product_code,
                cost_type_csv=cost_type_csv,
                price=price,
                price_incl=price_incl,
                link=link,
            ))

    return consumables, vat_rate, default_samples


def parse_storage_items(filepath: str) -> List[Consumable]:
    """Parse only the Storage section from the CSV."""
    csv.field_size_limit(10 * 1024 * 1024)
    items: List[Consumable] = []

    with open(filepath, newline="", encoding="utf-8-sig") as fh:
        reader = csv.reader(fh)
        rows = [[_clean(c) for c in row] for row in reader]

    in_storage = False
    header_seen = False

    for i, row in enumerate(rows):
        if _is_empty_row(row):
            continue
        first = row[0] if row else ""

        if "storage" in first.lower():
            in_storage = True
            header_seen = False
            continue

        if not in_storage:
            continue

        if not header_seen:
            header_seen = True
            continue

        # Must have at least size in col 1 and unit in col 2
        size_str = row[_STORAGE_COL_SIZE] if len(row) > _STORAGE_COL_SIZE else ""
        unit = row[_STORAGE_COL_UNIT] if len(row) > _STORAGE_COL_UNIT else ""
        if not size_str or not unit:
            break

        cost_type_csv = row[_STORAGE_COL_TYPE] if len(row) > _STORAGE_COL_TYPE and row[_STORAGE_COL_TYPE] else "onetime"

        try:
            price = parse_de(row[_STORAGE_COL_PRICE]) if len(row) > _STORAGE_COL_PRICE and row[_STORAGE_COL_PRICE] else 0.0
            price_incl = parse_de(row[_STORAGE_COL_PRICE_INCL]) if len(row) > _STORAGE_COL_PRICE_INCL and row[_STORAGE_COL_PRICE_INCL] else 0.0
        except (ValueError, IndexError):
            continue

        if price == 0.0 and price_incl == 0.0:
            continue

        name = row[_STORAGE_COL_NAME] if len(row) > _STORAGE_COL_NAME and row[_STORAGE_COL_NAME] else f"Festplatte"
        full_name = f"{name} ({size_str} {unit})"

        items.append(Consumable(
            name=full_name,
            section="Storage",
            anzahl=1,
            reactions=0,
            product_code=size_str + unit,
            cost_type_csv=cost_type_csv,
            price=price,
            price_incl=price_incl,
            link="",
        ))

    return items


# ---------------------------------------------------------------------------
#  CSV writing helpers (used by price editor)
# ---------------------------------------------------------------------------

def _fmt_csv_price(value: float) -> str:
    """Format a price for CSV output (German decimal, without €)."""
    s = f"{value:.2f}".replace('.', ',')
    # Remove unnecessary trailing zeros from the fractional part?
    # Keep .00 for consistency; no, follow original style: 334,9 not 334,90
    # Check if the value is a whole number or has .00 -> strip trailing zeros
    if s.endswith(',00'):
        s = s[:-3]
    elif s.endswith('0') and ',' in s:
        s = s.rstrip('0').rstrip(',')
    return s


def _recalc_price_incl(price_excl: float, vat_rate: float) -> float:
    """Calculate price incl. VAT from excl price."""
    return round(price_excl * (1 + vat_rate), 2)


def _recalc_price_per_rxn(price: float, reactions: int) -> str:
    """Calculate price per reaction for CSV output."""
    if reactions <= 0:
        return ""
    val = price / reactions
    s = f"{val:.2f}".replace('.', ',')
    # Strip unnecessary trailing zeros (keep at least one decimal)
    if '.' in s or ',' in s:
        s = s.rstrip('0').rstrip(',')
    return s


# ---------------------------------------------------------------------------
#  UI helpers
# ---------------------------------------------------------------------------

def prompt_float(prompt: str, default: Optional[float] = None) -> float:
    if default is not None:
        full = f"{prompt} [{fmt_de(default)}]: "
    else:
        full = f"{prompt}: "
    while True:
        raw = input(full).strip()
        if not raw:
            if default is not None:
                return default
            continue
        try:
            return parse_de(raw)
        except ValueError:
            print(f"  Ungültige Zahl: '{raw}'")


def prompt_int(prompt: str, default: Optional[int] = None) -> int:
    if default is not None:
        full = f"{prompt} [{default}]: "
    else:
        full = f"{prompt}: "
    while True:
        raw = input(full).strip()
        if not raw:
            if default is not None:
                return default
            continue
        try:
            return int(parse_de(raw))
        except ValueError:
            print(f"  Ungültige Zahl: '{raw}'")


def prompt_yesno(prompt: str, default: Optional[bool] = None) -> bool:
    if default is True:
        full = f"{prompt} [Y/n]: "
    elif default is False:
        full = f"{prompt} [y/N]: "
    else:
        full = f"{prompt} [y/n]: "
    while True:
        raw = input(full).strip().lower()
        if not raw:
            if default is not None:
                return default
            continue
        if raw in ("y", "yes", "j", "ja"):
            return True
        if raw in ("n", "no", "nein"):
            return False
        print("  Bitte 'y' oder 'n' eingeben.")


def print_header(text: str, width: int = 62):
    print()
    print("─" * width)
    print(f"  {text}")
    print("─" * width)


def print_table(headers: List[str], rows: List[List[str]],
                title: str = "", max_width: int = 100):
    try:
        from tabulate import tabulate
        print()
        if title:
            print(f"  {title}")
            print()
        print(tabulate(rows, headers=headers, tablefmt="simple",
                       stralign="right", numalign="right"))
        print()
    except ImportError:
        if title:
            print(f"\n  {title}\n")
        col_count = len(headers)
        widths = [len(h) for h in headers]
        for row in rows:
            for i, cell in enumerate(row):
                if i < col_count:
                    w = len(cell)
                    if w > widths[i]:
                        widths[i] = w
        total = sum(widths) + 3 * (col_count - 1) + 2
        if total > max_width:
            scale = max_width / total
            widths = [max(8, int(w * scale)) for w in widths]
        sep = "─" * (sum(widths) + 3 * (col_count - 1) + 2)
        print(sep)
        line = "  "
        for i, h in enumerate(headers):
            line += h.rjust(widths[i]) + "  "
        print(line)
        print(sep.replace("─", "═"))
        for row in rows:
            line = "  "
            for i, cell in enumerate(row):
                if i < col_count:
                    truncated = cell[:widths[i]]
                    line += truncated.rjust(widths[i]) + "  "
            print(line)
        print(sep)
        print()


# ---------------------------------------------------------------------------
#  Interactive selection
# ---------------------------------------------------------------------------

def select_from_section(items: List[Consumable], section_name: str,
                        total_runs: int, total_samples: int
                        ) -> List[Selection]:
    """Let user select items from a section.

    Cost type (Run/Sample/onetime) is read from the CSV – the user does NOT
    choose it interactively.
    """
    if not items:
        print(f"\n  (Keine Artikel in Kategorie '{section_name}')")
        return []

    selections: List[Selection] = []

    headers = ["#", "Name", "Code", "Typ", "Rxn/Kit", "Preis (exkl.)", "Preis (inkl.)"]
    table_rows = []
    for idx, item in enumerate(items, 1):
        rxn_str = str(item.reactions) if item.reactions else "–"
        type_str = COST_TYPE_LABEL.get(item.cost_type_csv, item.cost_type_csv)
        table_rows.append([
            str(idx),
            item.name[:55],
            item.product_code,
            type_str,
            rxn_str,
            fmt_eur(item.price),
            fmt_eur(item.price_incl),
        ])
    print_table(headers, table_rows, title=section_name)

    raw = input("  Artikel auswählen (Nummern kommagetrennt, 'all', oder 'skip'): ")
    raw = raw.strip().lower()

    if raw in ("", "skip", "s", "none", "n"):
        return []

    indices: List[int] = []
    if raw in ("all", "a", "*"):
        indices = list(range(1, len(items) + 1))
    else:
        for part in raw.split(","):
            part = part.strip().replace(".", "")
            if part and part.isdigit():
                idx = int(part)
                if 1 <= idx <= len(items):
                    indices.append(idx)
                else:
                    print(f"  Ungültige Nummer: {idx} (1–{len(items)})")

    if not indices:
        return []

    for idx in indices:
        item = items[idx - 1]
        internal_type = COST_TYPE_MAP.get(item.cost_type_csv, "variable")

        print(f"\n  → #{idx}: {item.name} ({item.product_code})")
        print(f"    Pack: {item.anzahl} Stück, {item.reactions} Reaktionen, "
              f"Typ: {COST_TYPE_LABEL.get(item.cost_type_csv, '?')}, "
              f"Preis: {fmt_eur(item.price)} exkl. / {fmt_eur(item.price_incl)} inkl.")

        if internal_type == "onetime":
            qty = prompt_float("  Einmalige Kosten (Gesamtbetrag)", default=item.price)
        else:
            if internal_type == "fixed":
                needed = total_runs
                label = "Runs"
            else:
                needed = total_samples
                label = "Proben"

            if item.reactions > 0:
                default_kits = math.ceil(needed / item.reactions)
            else:
                default_kits = 1

            print(f"    Benötigt: {needed} {label} "
                  f"→ empfohlen: {default_kits} Kit(s) "
                  f"(je {item.reactions} Reaktionen)")

            use_default = prompt_yesno("  Empfohlene Anzahl verwenden", default=True)
            qty = float(default_kits) if use_default else prompt_float("  Anzahl Kits stattdessen")

        selections.append(Selection(consumable=item, cost_type=internal_type, qty=qty))

    return selections


# ---------------------------------------------------------------------------
#  Calculations
# ---------------------------------------------------------------------------

def calculate_simple(selections: List[Selection],
                     samples_per_run: int,
                     ) -> Tuple[List[SimpleRow], float, float, float, float]:
    rows: List[SimpleRow] = []
    t_run = 0.0
    t_run_incl = 0.0
    t_sample = 0.0
    t_sample_incl = 0.0

    for sel in selections:
        c = sel.consumable
        if sel.cost_type == "onetime":
            rows.append(SimpleRow(name=c.name, cost_type="einmalig"))
            continue

        if c.reactions == 0:
            continue

        p_rxn = c.price_per_reaction
        p_rxn_incl = c.price_per_reaction_incl

        if sel.cost_type == "fixed":
            per_run = p_rxn
            per_run_incl = p_rxn_incl
            per_sample = per_run / samples_per_run
            per_sample_incl = per_run_incl / samples_per_run
        else:
            per_sample = p_rxn
            per_sample_incl = p_rxn_incl
            per_run = per_sample * samples_per_run
            per_run_incl = per_sample_incl * samples_per_run

        t_run += per_run
        t_run_incl += per_run_incl
        t_sample += per_sample
        t_sample_incl += per_sample_incl

        rows.append(SimpleRow(name=c.name, cost_type=sel.cost_type,
                              per_run=per_run, per_sample=per_sample,
                              per_run_incl=per_run_incl, per_sample_incl=per_sample_incl))

    return rows, t_run, t_sample, t_run_incl, t_sample_incl


def calculate_kits(selections: List[Selection],
                   samples_per_run: int,
                   num_runs: int,
                   vat_rate: float,
                   ) -> Tuple[List[KitRow], float, float]:
    rows: List[KitRow] = []
    total_excl = 0.0
    total_incl = 0.0

    for sel in selections:
        c = sel.consumable

        if sel.cost_type == "onetime":
            total_excl += sel.qty
            total_incl += sel.qty
            rows.append(KitRow(name=c.name, cost_type="einmalig",
                               rxns_per_kit=0, needed=0, kits_to_buy=0,
                               price_per_kit=sel.qty,
                               total_excl=sel.qty, total_incl=sel.qty))
            continue

        rxns = c.reactions if c.reactions > 0 else 1

        if sel.cost_type == "fixed":
            needed = num_runs
        else:
            needed = num_runs * samples_per_run

        kits = max(1, int(math.ceil(sel.qty)))
        price = c.price * kits
        price_incl = c.price_incl * kits
        total_excl += price
        total_incl += price_incl

        rows.append(KitRow(name=c.name, cost_type=sel.cost_type,
                           rxns_per_kit=rxns, needed=needed, kits_to_buy=kits,
                           price_per_kit=c.price,
                           total_excl=price, total_incl=price_incl))

    return rows, total_excl, total_incl


# ---------------------------------------------------------------------------
#  Output
# ---------------------------------------------------------------------------

def print_results(simple_rows: List[SimpleRow],
                  simple_totals: Tuple[float, float, float, float],
                  kit_rows: List[KitRow],
                  kit_totals: Tuple[float, float],
                  samples_per_run: int,
                  num_runs: int,
                  vat_rate: float,
                  onetime_total_excl: float = 0.0,
                  onetime_total_incl: float = 0.0):
    t_run, t_sample, t_run_incl, t_sample_incl = simple_totals
    kit_total_excl, kit_total_incl = kit_totals
    total_samples = num_runs * samples_per_run

    simple_consumable = [r for r in simple_rows if r.cost_type != "einmalig"]
    simple_onetime = [r for r in simple_rows if r.cost_type == "einmalig"]

    # ── Simple View ──
    headers = ["Artikel", "Typ", "Kosten/Run (exkl.)",
               "Kosten/Probe (exkl.)", "Kosten/Run (inkl.)",
               "Kosten/Probe (inkl.)"]
    table = []
    for r in simple_consumable:
        table.append([
            r.name[:50], r.cost_type,
            fmt_eur(r.per_run), fmt_eur(r.per_sample),
            fmt_eur(r.per_run_incl), fmt_eur(r.per_sample_incl),
        ])
    table.append(["─" * 50, "─" * 8, "─" * 12, "─" * 12, "─" * 12, "─" * 12])
    table.append(["GESAMT", "",
                  fmt_eur(t_run), fmt_eur(t_sample),
                  fmt_eur(t_run_incl), fmt_eur(t_sample_incl)])

    print_table(headers, table, title=(
        f"KOSTEN PRO RUN & PROBE  ({samples_per_run} Proben/Run, {num_runs} Runs"
        f" = {total_samples} Proben gesamt)"))

    if simple_onetime:
        print("  Einmalige Kosten (separat):")
        for r in simple_onetime:
            print(f"    • {r.name}")
        print(f"    → Gesamt: {fmt_eur(onetime_total_excl)} exkl. / "
              f"{fmt_eur(onetime_total_incl)} inkl.\n")

    # ── Kit Calculator ──
    headers2 = ["Artikel", "Typ", "Rxn/Kit", "Bedarf (Rxn)",
                "Kits kaufen", "Preis/Kit (exkl.)",
                "Total (exkl.)", "Total (inkl.)"]
    table2 = []
    for r in kit_rows:
        rxn_str = str(r.rxns_per_kit) if r.rxns_per_kit else "–"
        needed_str = str(r.needed) if r.needed else "–"
        kit_str = str(r.kits_to_buy) if r.kits_to_buy else "–"
        table2.append([
            r.name[:45], r.cost_type, rxn_str, needed_str, kit_str,
            fmt_eur(r.price_per_kit),
            fmt_eur(r.total_excl), fmt_eur(r.total_incl),
        ])
    table2.append(["─" * 45] + ["─" * 8] * 7)
    table2.append(["GESAMT", "", "", "", "", "",
                   fmt_eur(kit_total_excl), fmt_eur(kit_total_incl)])
    print_table(headers2, table2, title="KIT-RECHNER (was muss gekauft werden)")

    if onetime_total_excl > 0:
        print(f"  + Einmalige Kosten: {fmt_eur(onetime_total_excl)} exkl. / "
              f"{fmt_eur(onetime_total_incl)} inkl.")
        print(f"  + Gesamtprojekt: {fmt_eur(kit_total_excl + onetime_total_excl)} exkl. / "
              f"{fmt_eur(kit_total_incl + onetime_total_incl)} inkl.\n")

    # ── Summary ──
    print("═══ ZUSAMMENFASSUNG ═══")
    print(f"  Proben/Run:              {samples_per_run}")
    print(f"  Anzahl Runs:             {num_runs}")
    print(f"  Proben gesamt:           {num_runs * samples_per_run}")
    print(f"  MwSt-Satz:               {vat_rate * 100:.0f}%")
    print(f"  Kosten pro Run (exkl.):  {fmt_eur(t_run)}")
    print(f"  Kosten pro Run (inkl.):  {fmt_eur(t_run_incl)}")
    print(f"  Kosten pro Probe (exkl.): {fmt_eur(t_sample)}")
    print(f"  Kosten pro Probe (inkl.): {fmt_eur(t_sample_incl)}")
    print(f"  Kit-Gesamtkosten (exkl.): {fmt_eur(kit_total_excl)}")
    print(f"  Kit-Gesamtkosten (inkl.): {fmt_eur(kit_total_incl)}")
    if onetime_total_excl > 0:
        print(f"  Einmalige Kosten (exkl.): {fmt_eur(onetime_total_excl)}")
        print(f"  Einmalige Kosten (inkl.): {fmt_eur(onetime_total_incl)}")
    print()


# ---------------------------------------------------------------------------
#  Plotting
# ---------------------------------------------------------------------------

def plot_graphs(selections: List[Selection],
                samples_per_run: int,
                num_runs: int,
                vat_rate: float,
                output_pdf: str = "cost_analysis.pdf"):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.ticker as mticker
        from matplotlib.backends.backend_pdf import PdfPages
    except ImportError:
        print("  matplotlib nicht installiert – Grafiken werden übersprungen.")
        print("  Installiere mit: pip install matplotlib")
        return

    fixed_per_run = 0.0
    var_per_sample = 0.0
    has_minion = False
    has_promethion = False

    for sel in selections:
        c = sel.consumable
        if c.reactions == 0:
            continue
        if sel.cost_type == "fixed":
            fixed_per_run += c.price_per_reaction
        elif sel.cost_type == "variable":
            var_per_sample += c.price_per_reaction

    for sel in selections:
        c = sel.consumable
        code = c.product_code.upper()
        if "MIN114" in code:
            has_minion = True
        if "PRO114" in code or "PROM" in code:
            has_promethion = True

    if not has_minion and not has_promethion:
        has_minion = True
        has_promethion = True

    minion_price = 740.0
    promethion_price = 940.0
    total_samples = num_runs * samples_per_run

    with PdfPages(output_pdf) as pdf:
        # Graph 1: Barcoding curve
        fig, ax = plt.subplots(figsize=(8, 5))
        max_barcodes = 24
        x = list(range(1, max_barcodes + 1))

        if has_minion:
            y_minion = [(minion_price + fixed_per_run) / n + var_per_sample for n in x]
            ax.plot(x, y_minion, "o-", label="MinION Flow Cell",
                    linewidth=2, markersize=4, color="#2196F3")

        if has_promethion:
            y_prom = [(promethion_price + fixed_per_run) / n + var_per_sample for n in x]
            ax.plot(x, y_prom, "s-", label="PromethION Flow Cell",
                    linewidth=2, markersize=4, color="#FF5722")

        if samples_per_run <= max_barcodes:
            if has_minion:
                uc_minion = (minion_price + fixed_per_run) / samples_per_run + var_per_sample
                ax.plot(samples_per_run, uc_minion, "*", markersize=14, color="#2196F3", zorder=5)
                ax.annotate(f"{fmt_eur(uc_minion)}", (samples_per_run, uc_minion),
                            textcoords="offset points", xytext=(10, 10), fontsize=8, color="#2196F3")
            if has_promethion:
                uc_prom = (promethion_price + fixed_per_run) / samples_per_run + var_per_sample
                ax.plot(samples_per_run, uc_prom, "*", markersize=14, color="#FF5722", zorder=5)
                ax.annotate(f"{fmt_eur(uc_prom)}", (samples_per_run, uc_prom),
                            textcoords="offset points", xytext=(10, -15), fontsize=8, color="#FF5722")

        ax.set_xlabel("Anzahl Proben pro Flow Cell (Barcoding)", fontsize=11)
        ax.set_ylabel("Kosten pro Probe (€)", fontsize=11)
        ax.set_title("Barcoding senkt die Kosten pro Probe", fontsize=13, fontweight="bold")
        ax.legend(fontsize=9)
        ax.grid(True, alpha=0.3)
        ax.set_xlim(0, max_barcodes + 1)
        ax.xaxis.set_major_locator(mticker.MaxNLocator(integer=True))

        def german_fmt(x_val, _pos):
            return f"{x_val:,.2f} €".replace(",", "X").replace(".", ",").replace("X", ".")
        ax.yaxis.set_major_formatter(mticker.FuncFormatter(german_fmt))
        plt.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        # Graph 2: Cost scaling
        fig2, ax2 = plt.subplots(figsize=(8, 5))
        fc_price = promethion_price if has_promethion else minion_price
        fc_label = "PromethION" if has_promethion else "MinION"

        max_total = max(500, total_samples * 2)
        step = max(10, max_total // 100)
        x_total = list(range(step, max_total + step, step))
        strategies = [1, 4, 8, 12, 24]
        colors = ["#9E9E9E", "#FF9800", "#4CAF50", "#2196F3", "#9C27B0"]

        for strat, color in zip(strategies, colors):
            y_total = [math.ceil(n / strat) * (fc_price + fixed_per_run) + n * var_per_sample for n in x_total]
            ax2.plot(x_total, y_total, "-", color=color, linewidth=1.5, label=f"{strat} Proben/Run")

        user_cost_total = num_runs * (fc_price + fixed_per_run) + total_samples * var_per_sample
        ax2.plot(total_samples, user_cost_total, "D", markersize=10, color="red", zorder=5)
        ax2.annotate(
            f"Ihr Plan: {total_samples} Proben\n{fmt_eur(user_cost_total)}",
            (total_samples, user_cost_total),
            textcoords="offset points", xytext=(15, 10), fontsize=9, color="red",
            arrowprops=dict(arrowstyle="->", color="red", lw=1.5))

        ax2.set_xlabel("Gesamtzahl der Proben", fontsize=11)
        ax2.set_ylabel("Gesamtkosten (€)", fontsize=11)
        ax2.set_title(f"Gesamtkosten vs. Probengröße ({fc_label})", fontsize=13, fontweight="bold")
        ax2.legend(fontsize=9, title="Barcoding-Strategie")
        ax2.grid(True, alpha=0.3)
        ax2.yaxis.set_major_formatter(mticker.FuncFormatter(german_fmt))
        ax2.xaxis.set_major_formatter(mticker.FuncFormatter(
            lambda x_val, _pos: f"{int(x_val):,}".replace(",", ".")))
        plt.tight_layout()
        pdf.savefig(fig2)
        plt.close(fig2)

    print(f"  ✅ Grafik gespeichert: {output_pdf}\n")


# ---------------------------------------------------------------------------
#  Price Editor
# ---------------------------------------------------------------------------

def update_prices(filepath: str):
    """Interactive price editor – lets the user browse, edit, and save prices."""
    csv.field_size_limit(10 * 1024 * 1024)

    # ── Read full CSV ──
    with open(filepath, newline="", encoding="utf-8-sig") as fh:
        reader = csv.reader(fh)
        all_rows: List[List[str]] = [list(row) for row in reader]

    # Parse current VAT from the file
    vat_rate = 0.19
    for row in all_rows:
        if row and _clean(row[0]).lower().startswith("mwst"):
            if len(row) > 1 and row[1]:
                try:
                    vat_rate = parse_de(row[1])
                except ValueError:
                    pass
            break

    def _find_category_boundaries(rows):
        """Return dict of category_name -> (start_idx, end_idx) in the rows list."""
        cats = {}
        current_cat = None
        cat_start = None
        for i, row in enumerate(rows):
            cleaned = [_clean(c) for c in row]
            first = cleaned[0] if cleaned else ""

            if _is_empty_row(row):
                if current_cat and cat_start is not None:
                    cats[current_cat] = (cat_start, i)
                current_cat = None
                cat_start = None
                continue

            new_cat = None
            if "dna/rna iso" in first.lower():
                new_cat = "DNA/RNA-Isolation"
            elif "sequencing consumables (nanopore)" in first.lower():
                new_cat = "Nanopore Sequenzier-Verbrauch"
            elif "sequencing consumables (illumina)" in first.lower():
                new_cat = "Illumina Sequenzier-Verbrauch"
            elif "storage" in first.lower():
                new_cat = "Lager (Festplatten)"

            if new_cat:
                if current_cat and cat_start is not None:
                    cats[current_cat] = (cat_start, i)
                current_cat = new_cat
                cat_start = i + 1
                continue
        # Close last category
        if current_cat and cat_start is not None:
            cats[current_cat] = (cat_start, len(rows))
        return cats

    categories = _find_category_boundaries(all_rows)

    # ── Main editor loop ──
    while True:
        print()
        print("╔═════════════════════════════════════════════════╗")
        print("║        PREISE AKTUALISIEREN                     ║")
        print("╠═════════════════════════════════════════════════╣")
        print("║  Kategorie wählen:                              ║")
        cat_keys = list(categories.keys())
        for idx, name in enumerate(cat_keys, 1):
            print(f"║    {idx} – {name}")
        print(f"║    0 – Zurück zum Hauptmenü                      ║")
        print("╚═════════════════════════════════════════════════╝")

        raw = input("  Bereich: ").strip()
        if raw in ("0", "", "q"):
            return
        try:
            cat_idx = int(raw) - 1
            if cat_idx < 0 or cat_idx >= len(cat_keys):
                print(f"  Ungültig (1–{len(cat_keys)})")
                continue
        except ValueError:
            print("  Bitte eine Zahl eingeben.")
            continue

        cat_name = cat_keys[cat_idx]
        start, end = categories[cat_name]

        # Skip header row within category
        data_start = start
        for j in range(start, end):
            if j < len(all_rows) and _is_data_header(all_rows[j]):
                data_start = j + 1
                break

        # ── Edit items in this category ──
        while True:
            # Build item list for this category
            item_rows: List[Tuple[int, List[str]]] = []
            for j in range(data_start, end):
                row = all_rows[j]
                if j < len(all_rows) and not _is_empty_row(row):
                    item_rows.append((j, row))

            if not item_rows:
                print("  (Keine Einträge in dieser Kategorie)")
                break

            # Display items
            if cat_name == "Lager (Festplatten)":
                is_storage = True
                display_headers = ["#", "Name", "Größe", "Einheit", "Typ", "Preis (exkl.)", "Preis (inkl.)"]
                display_rows = []
                for idx, (j, row) in enumerate(item_rows, 1):
                    name = row[_STORAGE_COL_NAME] if len(row) > _STORAGE_COL_NAME else ""
                    size = row[_STORAGE_COL_SIZE] if len(row) > _STORAGE_COL_SIZE else ""
                    unit = row[_STORAGE_COL_UNIT] if len(row) > _STORAGE_COL_UNIT else ""
                    ctype = COST_TYPE_LABEL.get(row[_STORAGE_COL_TYPE], row[_STORAGE_COL_TYPE]) if len(row) > _STORAGE_COL_TYPE else "?"
                    price = fmt_eur(parse_de(row[_STORAGE_COL_PRICE])) if len(row) > _STORAGE_COL_PRICE and row[_STORAGE_COL_PRICE] else "–"
                    price_incl = fmt_eur(parse_de(row[_STORAGE_COL_PRICE_INCL])) if len(row) > _STORAGE_COL_PRICE_INCL and row[_STORAGE_COL_PRICE_INCL] else "–"
                    display_rows.append([str(idx), name[:40], size, unit, ctype, price, price_incl])
            else:
                is_storage = False
                display_headers = ["#", "Name", "Code", "Typ", "Rxn/Kit", "Preis (exkl.)", "Preis (inkl.)"]
                display_rows = []
                for idx, (j, row) in enumerate(item_rows, 1):
                    name = row[_COL_NAME] if len(row) > _COL_NAME else ""
                    code = row[_COL_CODE] if len(row) > _COL_CODE else ""
                    rxns = row[_COL_RXNS] if len(row) > _COL_RXNS else "–"
                    ctype = COST_TYPE_LABEL.get(row[_COL_TYPE], row[_COL_TYPE]) if len(row) > _COL_TYPE else "?"
                    price = fmt_eur(parse_de(row[_COL_PRICE])) if len(row) > _COL_PRICE and row[_COL_PRICE] else "–"
                    price_incl = fmt_eur(parse_de(row[_COL_PRICE_INCL])) if len(row) > _COL_PRICE_INCL and row[_COL_PRICE_INCL] else "–"
                    display_rows.append([str(idx), name[:40], code, ctype, rxns, price, price_incl])

            print_table(display_headers, display_rows, title=cat_name)

            raw2 = input("  Nummer zum Bearbeiten (0 = zurück): ").strip()
            if raw2 in ("0", "", "q"):
                break

            try:
                item_idx = int(raw2) - 1
                if item_idx < 0 or item_idx >= len(item_rows):
                    print(f"  Ungültig (1–{len(item_rows)})")
                    continue
            except ValueError:
                print("  Bitte eine Zahl eingeben.")
                continue

            actual_row_idx, row = item_rows[item_idx]

            # ── Edit the item ──
            if is_storage:
                name = row[_STORAGE_COL_NAME] if len(row) > _STORAGE_COL_NAME else "Festplatte"
                size = row[_STORAGE_COL_SIZE] if len(row) > _STORAGE_COL_SIZE else ""
                unit = row[_STORAGE_COL_UNIT] if len(row) > _STORAGE_COL_UNIT else ""
                print(f"\n  → {name} ({size} {unit})")

                current_price = parse_de(row[_STORAGE_COL_PRICE]) if len(row) > _STORAGE_COL_PRICE and row[_STORAGE_COL_PRICE] else 0.0
                new_price = prompt_float("    Neuer Preis (exkl.)", default=current_price)

                new_price_incl = _recalc_price_incl(new_price, vat_rate)
                print(f"    → Preis inkl. ({vat_rate*100:.0f}% MwSt): {fmt_eur(new_price_incl)}")
                accept = prompt_yesno("    Übernehmen", default=True)

                if accept:
                    # Update price columns
                    while len(row) <= _STORAGE_COL_PRICE_INCL:
                        row.append("")
                    row[_STORAGE_COL_PRICE] = _fmt_csv_price(new_price)
                    row[_STORAGE_COL_PRICE_INCL] = _fmt_csv_price(new_price_incl)

                    # Optionally edit cost type
                    cur_type = row[_STORAGE_COL_TYPE] if len(row) > _STORAGE_COL_TYPE else "onetime"
                    new_type = input(f"    Typ [{cur_type}] (Run/Sample/onetime): ").strip()
                    if new_type:
                        row[_STORAGE_COL_TYPE] = new_type

                    print("    ✓ Aktualisiert")
            else:
                name = row[_COL_NAME] if len(row) > _COL_NAME else ""
                code = row[_COL_CODE] if len(row) > _COL_CODE else ""
                print(f"\n  → {name} ({code})")

                current_price = parse_de(row[_COL_PRICE]) if len(row) > _COL_PRICE and row[_COL_PRICE] else 0.0
                new_price = prompt_float("    Neuer Preis (exkl.)", default=current_price)

                new_price_incl = _recalc_price_incl(new_price, vat_rate)
                print(f"    → Preis inkl. ({vat_rate*100:.0f}% MwSt): {fmt_eur(new_price_incl)}")
                accept = prompt_yesno("    Übernehmen", default=True)

                if accept:
                    # Update price columns
                    while len(row) <= _COL_PRICE_INCL:
                        row.append("")
                    row[_COL_PRICE] = _fmt_csv_price(new_price)
                    row[_COL_PRICE_INCL] = _fmt_csv_price(new_price_incl)

                    # Recalculate Kosten/Reaktion
                    rxns = 0
                    if len(row) > _COL_RXNS and row[_COL_RXNS]:
                        try:
                            rxns = int(parse_de(row[_COL_RXNS]))
                        except ValueError:
                            pass
                    row[_COL_PRICE_PER_RXN] = _recalc_price_per_rxn(new_price, rxns)

                    # Optionally edit cost type
                    cur_type = row[_COL_TYPE] if len(row) > _COL_TYPE else "Sample"
                    new_type = input(f"    Typ [{cur_type}] (Run/Sample/onetime): ").strip()
                    if new_type:
                        row[_COL_TYPE] = new_type

                    print("    ✓ Aktualisiert")

            # ── Write back to CSV immediately ──
            with open(filepath, "w", newline="", encoding="utf-8-sig") as fh:
                writer = csv.writer(fh, lineterminator="\r\n")
                for r in all_rows:
                    writer.writerow(r)

            # Update the stand: date
            for r in all_rows:
                if r and _clean(r[0]).lower().startswith("stand"):
                    if len(r) > 1:
                        r[1] = date.today().strftime("%d.%m.%Y")
                    break

            with open(filepath, "w", newline="", encoding="utf-8-sig") as fh:
                writer = csv.writer(fh, lineterminator="\r\n")
                for r in all_rows:
                    writer.writerow(r)

    print()


# ---------------------------------------------------------------------------
#  Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Nanopore Sequencing Cost Calculator",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__)
    parser.add_argument("--csv", default="kostenkalkulationNanopore.csv",
                        help="Pfad zur Preis-CSV")
    parser.add_argument("--output", default="cost_analysis.pdf",
                        help="Name der Ausgabe-PDF")
    args = parser.parse_args()

    csv_path = args.csv
    output_pdf = args.output

    if not os.path.exists(csv_path):
        print(f"❌ CSV nicht gefunden: {csv_path}")
        sys.exit(1)

    # ── Menu ──
    print()
    print("╔════════════════════════════════════════════════════════╗")
    print("║     Nanopore Sequencing Cost Calculator               ║")
    print("╠════════════════════════════════════════════════════════╣")
    print("║                                                     ║")
    print("║  (B)erechnen  –  Kosten berechnen                     ║")
    print("║  (P)reise aktualisieren  –  CSV-Preise bearbeiten     ║")
    print("║  (E)nde                                              ║")
    print("║                                                     ║")
    print("╚════════════════════════════════════════════════════════╝")

    action = input("  Auswahl [B]: ").strip().lower()
    if action in ("p", "preise", "preis"):
        update_prices(csv_path)
        return
    elif action in ("e", "ende", "exit", "quit"):
        print("  Tschüss!")
        return

    # ── Parse data ──
    consumables, vat_rate, default_samples = parse_csv(csv_path)
    storage_items = parse_storage_items(csv_path)

    print(f"\n  📄 {csv_path}")
    print(f"     {len(consumables)} Verbrauchsmaterialien, {len(storage_items)} Lagerartikel")
    print(f"     MwSt: {vat_rate * 100:.0f}%\n")

    sections: Dict[str, List[Consumable]] = {}
    for c in consumables:
        sections.setdefault(c.section, []).append(c)

    # ── Parameters ──
    print_header("GRUNDPARAMETER")
    vat_rate = prompt_float("  MwSt-Satz", default=vat_rate)
    samples_per_run = prompt_int("  Proben pro Flow Cell", default=8)
    num_runs = prompt_int("  Anzahl Sequencing Runs", default=10)
    total_samples = num_runs * samples_per_run
    print(f"\n  → {total_samples} Proben gesamt ({num_runs} Runs × {samples_per_run} Proben/Run)\n")

    # ── Selection ──
    all_selections: List[Selection] = []

    section_order = [
        ("DNA/RNA iso", "DNA/RNA-Isolation"),
        ("Sequencing consumables (Nanopore)", "Nanopore Sequenzier-Verbrauch"),
        ("Sequencing consumables (Illumina)", "Illumina Sequenzier-Verbrauch"),
    ]

    for sec_key, sec_label in section_order:
        items = sections.get(sec_key, [])
        if not items:
            continue
        print_header(sec_label)
        sels = select_from_section(items, sec_label, total_runs=num_runs, total_samples=total_samples)
        all_selections.extend(sels)

    if storage_items:
        print_header("LAGER / EINMALIGE KOSTEN")
        sels = select_from_section(storage_items, "Lager (Festplatten etc.)",
                                   total_runs=num_runs, total_samples=total_samples)
        all_selections.extend(sels)

    if not all_selections:
        print("\n  Keine Artikel ausgewählt.")
        sys.exit(0)

    # ── Calculate ──
    print_header("ERGEBNISSE")
    simple_rows, tr, ts, tri, tsi = calculate_simple(all_selections, samples_per_run)
    onetime_excl = sum(s.qty for s in all_selections if s.cost_type == "onetime")
    onetime_incl = onetime_excl
    kit_rows, ke, ki = calculate_kits(all_selections, samples_per_run, num_runs, vat_rate)

    print_results(simple_rows, (tr, ts, tri, tsi),
                  kit_rows, (ke, ki),
                  samples_per_run, num_runs, vat_rate,
                  onetime_excl, onetime_incl)

    # ── Plots ──
    if prompt_yesno("  Grafiken als PDF erstellen", default=True):
        plot_graphs(all_selections, samples_per_run, num_runs, vat_rate, output_pdf=output_pdf)

    # ── Save CSV ──
    if prompt_yesno("  Ergebnisse als CSV speichern", default=False):
        csv_out = "cost_calculation_results.csv"
        with open(csv_out, "w", newline="", encoding="utf-8-sig") as fh:
            writer = csv.writer(fh)
            writer.writerow(["Item", "Type", "Cost/Run (excl)", "Cost/Sample (excl)",
                             "Cost/Run (incl)", "Cost/Sample (incl)"])
            for r in simple_rows:
                writer.writerow([r.name, r.cost_type, fmt_de(r.per_run), fmt_de(r.per_sample),
                                 fmt_de(r.per_run_incl), fmt_de(r.per_sample_incl)])
            writer.writerow([])
            writer.writerow(["TOTAL", "", fmt_de(tr), fmt_de(ts), fmt_de(tri), fmt_de(tsi)])
        print(f"  ✅ Ergebnisse gespeichert: {csv_out}")

    print("\n  ✨ Fertig!")


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\n\n  Abgebrochen.")
        sys.exit(0)
    except Exception as e:
        print(f"\n  ❌ Fehler: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)
