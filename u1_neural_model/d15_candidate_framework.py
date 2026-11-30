"""D15: provisional candidate-framework SPECIFICATION (read-only; no simulation).

This module does NOT build a runnable neuron and makes NO biological-validation
claim. Given the still-open identifiability (D5/D6) and model-selection (D7/D8)
questions, a full candidate simulator would require inventing a soma<->dendrite
coupling absent from the frozen model -- which the audit forbids. Instead this
module encodes the agreed ARCHITECTURE as data, with explicit provenance tags,
qualification, open decisions, and a frozen-integrity check.

Components (all read-only; nothing frozen is modified):
  * SomaSpec     : frozen 2D U(1) (u1_neuron.py).
  * PhaseSpec    : H7 phase candidate (D9/D10), provisional.
  * DendriticSpec: multi-branch passive+NMDA layer (D13/D14), illustrative consts.

Provenance tags: "published" | "calibrated" | "illustrative".
"""
from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
from pathlib import Path

import d12_cable_foundations as d12
import d13_branch_nonlinearity as d13
import d14_branch_coupling as d14

_HERE = Path(__file__).resolve().parent

# Frozen files and their recorded SHA256 prefixes (first 8 hex chars).
FROZEN = {
    "u1_neuron.py": "c8987c29",
    "hh_reference.py": "a2fb1494",
    "hh_phase_fit.py": "ba4fe8fb",
    "hh_phase_fit_table.json": "a716cb47",
    "d12_cable_foundations.py": "c2533c32",
}


def _sha8(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:8]


@dataclass(frozen=True)
class SomaSpec:
    name: str = "U(1)"
    state_dim: int = 2
    regularity: str = "C1_not_C2"
    source: str = "u1_neuron.py (frozen, read-only)"
    provenance: str = "published+calibrated"
    triangular: bool = True          # radial independent of phase (D9)


@dataclass(frozen=True)
class PhaseSpec:
    name: str = "H7"
    source: str = "D9/D10 (HH 7th-order phase candidate)"
    provenance: str = "calibrated"
    provisional: bool = True
    sufficient_order: int = 7


@dataclass(frozen=True)
class DendriticSpec:
    name: str = "multi-branch passive+NMDA"
    source: str = "D13/D14 (reuses D12 cable)"
    provenance: str = "illustrative"
    n: int = 20
    m: int = 3
    coupling: str = "G_eff = g_c g_c / g_soma (weak-coupling additive)"
    reduction_valid_only_for: str = "L << lambda"


@dataclass
class CandidateFramework:
    soma: SomaSpec = field(default_factory=SomaSpec)
    phase: PhaseSpec = field(default_factory=PhaseSpec)
    dendrite: DendriticSpec = field(default_factory=DendriticSpec)

    # -- honesty hooks -----------------------------------------------------
    def is_validated(self) -> bool:
        """Always False: the framework is provisional (V0-V2 only)."""
        return False

    def qualification(self) -> str:
        return (
            "PROVISIONAL architecture specification only. Identifiability is "
            "local, model-conditional, noise-free (NOT global, NOT under noisy "
            "biological data). No model uniquely selected (D7/D8 open). Phase "
            "H7 is best-available but unvalidated (D9/D10). Dendritic constants "
            "are illustrative. No biological-validation claim (V0-V2 only)."
        )

    def open_decisions(self) -> list[str]:
        return [
            "D7/D8: U(1) vs HH vs reduced soma discrimination (held-out rate "
            "unpredicted by all).",
            "D9/D10: phase model choice (H7 provisional).",
            "D5/D6: global / noisy identifiability of (A,p1,p2).",
            "D14: strong-coupling independence failure.",
            "Plasticity mechanism + target (D15 spec only).",
        ]

    def provenance_report(self) -> dict:
        return {
            "soma": self.soma.provenance,
            "phase": self.phase.provenance,
            "dendrite": self.dendrite.provenance,
        }

    # -- integrity ---------------------------------------------------------
    def validate_structure(self) -> dict:
        """Assert frozen files unchanged and components present."""
        out = {"frozen": {}, "components": {}}
        for fname, pref in FROZEN.items():
            p = _HERE / fname
            ok = p.exists() and _sha8(p) == pref
            out["frozen"][fname] = ok
        out["components"] = {
            "soma": self.soma.name == "U(1)",
            "phase": self.phase.name == "H7",
            "dendrite": self.dendrite.name.startswith("multi-branch"),
            "triangular": self.soma.triangular,
        }
        return out


def main():
    fw = CandidateFramework()
    print("=" * 92)
    print("D15  PROVISIONAL CANDIDATE FRAMEWORK (specification; not a simulator)")
    print("=" * 92)
    print(f"Soma     : {fw.soma.name} (dim {fw.soma.state_dim}, {fw.soma.regularity}, "
          f"{fw.soma.provenance})")
    print(f"Phase    : {fw.phase.name} ({fw.phase.provenance}, "
          f"provisional={fw.phase.provisional})")
    print(f"Dendrite : {fw.dendrite.name} ({fw.dendrite.provenance}), "
          f"m={fw.dendrite.m}, n={fw.dendrite.n}")
    print(f"Coupling : {fw.dendrite.coupling}")
    print(f"Reduction: valid only for {fw.dendrite.reduction_valid_only_for}")
    print()
    print(f"is_validated() -> {fw.is_validated()}")
    print("Qualification:")
    print(f"  {fw.qualification()}")
    print("Open decisions:")
    for d in fw.open_decisions():
        print(f"  - {d}")
    print("Provenance:", fw.provenance_report())
    print()
    v = fw.validate_structure()
    all_ok = all(v["frozen"].values()) and all(
        v["components"][k] for k in ("soma", "phase", "dendrite", "triangular"))
    print(f"Frozen integrity: {v['frozen']}")
    print(f"Components     : {v['components']}")
    print(f"STRUCTURE OK   : {all_ok}")
    print("=" * 92)
    print("END D15. Specification only; provisional (V0-V2). No frozen file modified.")


if __name__ == "__main__":
    main()