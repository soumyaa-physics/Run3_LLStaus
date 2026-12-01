# to run: python3 -m pepper.runproc stau_processor_trigger_study_signal.py configs/proc_2024/stau2024_trigger_study.json --debug
#   --condor 200 --output trigger_signal_study
# Signal-only trigger efficiency study (no IsoMu24, no muon tag).
import os
import sys
import logging
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stau_processor_trigger_study import TriggerBase

logger = logging.getLogger(__name__)

class Processor(TriggerBase):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        if self.config["apply_trigger"]:
            logger.error("The IsoMu24 trigger is not turned off")
            raise RuntimeError(
                "This processor requires apply_trigger = false"
            )

    """Signal-only: all behaviour comes from TriggerBase defaults (no tag hooks)."""
    pass
