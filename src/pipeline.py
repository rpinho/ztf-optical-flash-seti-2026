"""Joint 3-detector ensemble pipeline (A: Recurrence, B: Morphology, C: Multi-Catalog/Physical Veto)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict

from src.detector_a_recurrence import DetectorAResult, run_detector_a
from src.detector_b_morphology import DetectorBResult, run_detector_b
from src.detector_c_veto import DetectorCResult, run_detector_c
from src.models import TransientLocus


@dataclass
class PipelineResult:
    locus_id: str
    ra: float
    dec: float
    source_tag: str
    det_a: DetectorAResult
    det_b: DetectorBResult
    det_c: DetectorCResult
    pass_ab: bool
    pass_ac: bool
    pass_bc: bool
    pass_all: bool
    joint_score: float

    def to_dict(self) -> Dict:
        return {
            "locus_id": self.locus_id,
            "ra": self.ra,
            "dec": self.dec,
            "source_tag": self.source_tag,
            "pass_a": self.det_a.pass_a,
            "pass_b": self.det_b.pass_b,
            "pass_c": self.det_c.pass_c,
            "pass_ab": self.pass_ab,
            "pass_ac": self.pass_ac,
            "pass_bc": self.pass_bc,
            "pass_all": self.pass_all,
            "joint_score": self.joint_score,
            "detector_a": self.det_a.to_dict(),
            "detector_b": self.det_b.to_dict(),
            "detector_c": self.det_c.to_dict(),
        }


def score_locus(locus: TransientLocus) -> PipelineResult:
    """Independently run Detectors A, B, and C and combine their decisions."""
    res_a = run_detector_a(locus)
    res_b = run_detector_b(locus)
    res_c = run_detector_c(locus)

    pass_ab = res_a.pass_a and res_b.pass_b
    pass_ac = res_a.pass_a and res_c.pass_c
    pass_bc = res_b.pass_b and res_c.pass_c
    pass_all = res_a.pass_a and res_b.pass_b and res_c.pass_c

    joint_score = 0.5 * (res_a.score_a + res_b.score_b) if res_c.pass_c else 0.1 * (res_a.score_a + res_b.score_b)

    return PipelineResult(
        locus_id=locus.locus_id,
        ra=locus.ra,
        dec=locus.dec,
        source_tag=locus.source_tag,
        det_a=res_a,
        det_b=res_b,
        det_c=res_c,
        pass_ab=pass_ab,
        pass_ac=pass_ac,
        pass_bc=pass_bc,
        pass_all=pass_all,
        joint_score=float(joint_score),
    )
