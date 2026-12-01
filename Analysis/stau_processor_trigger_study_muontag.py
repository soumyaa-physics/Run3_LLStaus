# to run: python3 -m pepper.runproc stau_processor_trigger_study_muontag.py configs/proc_2024/stau2024_trigger_study.json --debug
#   --condor 200 --output trigger_isomu24_study
# Trigger study with IsoMu24 auxiliary trigger + one tight tag muon (WCR / data).
import os
import sys
import logging
import awkward as ak
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stau_processor_trigger_study import TriggerBase, zero_handler

logger = logging.getLogger(__name__)

class Processor(TriggerBase):
    """Adds IsoMu24 + single tag muon on top of TriggerBase."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        if not self.config["apply_trigger"]:
            logger.error("The IsoMu24 trigger is not turned on")
            raise RuntimeError(
                "This processor requires apply_trigger = true"
            )

    # ------------------------------------------------------------------ hooks
    def add_tag_selection(self, selector):
        selector.add_cut("mu_trigger_pass", self.mu_trigger_pass)
        selector.set_column("Muon_tag", self.muons_tag)
        selector.add_cut("single_muon_tag", self.single_muon_tag_cut)
        # selector.add_cut("Lead_pass_trigger", self.lead_pass_trigger)
        # selector.add_cut("muon_sfs", partial(self.get_muon_sfs, is_mc=is_mc))  # does not work

    def veto_exclusion_mask(self, data, muons):
        """Tag muon must not count towards the loose-muon veto."""
        return self._is_tag(muons)

    def remove_overlap(self, data, jets):
        """Keep jets with no tag muon within tag_muon_veto_dR."""
        muons = data["Muon_tag"]
        mu_b = muons[:, None, :]
        deta = jets.eta[:, :, None] - mu_b.eta
        dphi = (jets.phi[:, :, None] - mu_b.phi + np.pi) % (2 * np.pi) - np.pi
        dR = np.sqrt(deta ** 2 + dphi ** 2)
        has_muon_match = ak.any(dR < self.config["tag_muon_veto_dR"], axis=-1)
        return jets[~has_muon_match]

    # ------------------------------------------------------------ tag muon
    def _is_tag(self, muons):
        return (
            (muons.pt > self.config["muon_pt_min"])
            & (muons.eta < self.config["muon_eta_max"])
            & (muons.eta > self.config["muon_eta_min"])
            & (muons[self.config["muon_ID"]] == 1)
            & (muons.pfIsoId >= self.config["muon_pfIsoId"])
            & (abs(muons.dxy) <= self.config["muon_absdxy"])
            & (abs(muons.dz) <= self.config["muon_absdz"])
        )

    @zero_handler
    def mu_trigger_pass(self, data):
        return data["HLT"]["IsoMu24"]

    @zero_handler
    def muons_tag(self, data):
        muons = data["Muon"]
        return muons[self._is_tag(muons)]

    @zero_handler
    def single_muon_tag_cut(self, data):
        return ak.num(data["Muon_tag"]) == 1

    @zero_handler
    def lead_pass_trigger(self, data):
        lead_muons = data["Muon_tag"][:, :1]
        trig_muons = data["TrigObj"]
        trig_muons = trig_muons[
            (abs(trig_muons.id) == 13) & (trig_muons.filterBits >= 8)
        ]
        matches, dRlist = lead_muons.nearest(trig_muons, return_metric=True, threshold=0.2)
        has_matched = ~ak.is_none(matches, axis=1)
        return has_matched[:, 0]

    @zero_handler
    def get_muon_sfs(self, data, is_mc):
        weight = np.ones(len(data))
        if is_mc:
            muons = data["Muon_tag"]
            id_iso_sfs, systematics = self.muon_sfs(muons, sfs_name_config="muon_sf")
            weight *= ak.to_numpy(id_iso_sfs)
            muon_leading = muons[:, :1]  # trigger SFs only on leading muon
            mu_trigger_sfs, systematics_trig = self.muon_sfs(
                muon_leading, sfs_name_config="muon_sf_trigger")
            weight *= ak.to_numpy(mu_trigger_sfs)
            systematics.update(systematics_trig)
            return weight, systematics
        return weight
