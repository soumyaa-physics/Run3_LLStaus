# to run: python3 -m pepper.runproc stau_processor_trigger_study.py configs/proc_2024/stau2024_trigger_study.json --debug
#   --condor 200 --output prod_v1
import pepper
import logging
import awkward as ak
from functools import partial
import awkward as ak
import numpy as np
import pepper
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# from stau_processor_base import BaseProcessor  
from stau_processor_base_trigger_study import TriggerProcessor

logger = logging.getLogger(__name__)

TRIG_ORDER = [
    ("PFMET",          "HLT_PFMET120_PFMHT120_IDTight"),
    ("PFMETnoMu",      "HLT_PFMETNoMu120_PFMHTNoMu120_IDTight"),
    ("PromptDiTau",    "HLT_DoublePNetTauhPFJet30_Medium_L2NN_eta2p3"),
    ("DisplacedDiTau", "HLT_DoubleMediumChargedIsoDisplacedPFTauHPS32_Trk1_eta2p1"),
]

TRG_COLS = ["trg_INC", "trg_INC_PFjet"] + [f"trg_{s}" for s, _ in TRIG_ORDER]
TRIGGER_CATEGORIES = {
    "trigger_regions": TRG_COLS
}
SHORT = [s for s, _ in TRIG_ORDER]
PF_BIT = len(TRIG_ORDER)

def cat_name(code):
    fired = [SHORT[i] for i in range(len(SHORT)) if (code >> i) & 1]
    pf = "PFjet" if (code >> PF_BIT) & 1 else "noPFjet"
    return f"{pf}__{'_'.join(fired) if fired else 'none'}"

CAT_NAMES = [cat_name(c) for c in range(2 ** (len(SHORT) + 1))]

class Processor(TriggerProcessor):
    """Signal-region processor. Shared functions come from BaseProcessor."""
    def zero_handler(func):
        def _function(self, data, *args, **kwargs):
            if len(data) > 0: return func(self, data, *args, **kwargs)
            else: return ak.Array([])
        return _function

    def __init__(self, config, eventdir):
        # Base __init__ sets histogram_format and calls the pepper init
        super().__init__(config, eventdir)

        if "pileup_reweighting" not in config:
            logger.error("No pileup reweigthing specified")
        if "DY_ZptLO_weights" not in config:
            logger.error("No DY k-factor specified")
        if "MET_trigger_sfs" not in config:
            logger.error("No MET trigger scale factors specified")

        if "DY_jet_reweight" not in config or len(config["DY_jet_reweight"]) == 0:
            logger.error("No DY jet-binned sample stitching is specified")
        if "W_jet_reweight" not in config or len(config["W_jet_reweight"]) == 0:
            logger.error("No WjetsToLNu jet-binned sample stitching is specified")

        if "jet_fake_rate" not in config and len(config["jet_fake_rate"]) == 0:
            self.predict_jet_fakes = False
            logger.warning("No jet fake rate specified")
        else:
            self.predict_jet_fakes = config["predict_yield"]

        if "jet_veto_map" not in config:
            logger.error("No jet veto map is specified")

        if ("jet_uncertainty" not in config and config["compute_systematics"]):
            logger.warning("No jet uncertainty specified")

        if ("jet_resolution" not in config or "jet_ressf" not in config):
            logger.warning("No jet resolution or no jet resolution scale "
                           "factor specified. This is necessary for "
                           "smearing, even if not computing systematics")
        if "jet_correction_mc" not in config and (
                ("jet_resolution" in config and "jet_ressf" in config) or
                ("reapply_jec" in config and config["reapply_jec"])):
            raise pepper.config.ConfigError(
                "Need jet_correction_mc for propagating jet "
                "smearing/variation to MET or because reapply_jec is true")
        if ("jet_correction_data" not in config and "reapply_jec" in config
                and config["reapply_jec"]):
            raise pepper.config.ConfigError(
                "Need jet_correction_data because reapply_jec is true")

        if config["propagate_eff_factors"] and "signal_eff_factors" in config:
            self.propagate_eff_factors = True
        else:
            self.propagate_eff_factors = False

    def process_selection(self, selector, dsname, is_mc, filler):
        era = self.get_era(selector.data, is_mc)

        if self.config["stau_properties_study"]:
            assert dsname.startswith("SMS-TStauStau")
            self.signal_process_study(selector, dsname, is_mc)
            return

        # Triggers, MET filters, PV 
        selector.add_cut("MET", self.MET_cut)
        self.add_trigger(selector, dsname, is_mc)
        self.add_quality_cuts(selector, is_mc)
        selector.add_cut("mu_trigger_pass", self.mu_trigger_pass)
        # one tight tag muon
        selector.set_column("Muon_tag", self.muons_tag)
        selector.add_cut("single_muon_tag", self.single_muon_tag_cut)
        # selector.add_cut("Lead_pass_trigger", self.lead_pass_trigger)
        # selector.add_cut("muon_sfs", partial(self.get_muon_sfs, is_mc=is_mc)) # this does not work

        # lepton selection
        logger.debug("Running lepton veto")
        selector.set_column("muon_veto", self.muons_veto)
        selector.add_cut("loose_muon_veto", self.loose_muon_veto_cut)
        selector.set_column("electron_veto", self.electron_veto)
        selector.add_cut("loose_electron_veto", self.loose_electron_veto_cut)
        selector.set_column("taus_in_events", self.tau)

        # if is_mc:
        #     selector.set_column("sum_ll_gen", self.sum_ll_gen)
        selector.set_column("Jet_select", self.jet_selection_isojets)
        if self.config["b-veto"]:
            selector.add_cut("b-veto", partial(self.b_tagged_jet_cut, name="Jet_select"))

        # ---------------------- jet selections - to match baseline region ----------------------
        selector.set_multiple_columns(self.missing_energy)

        selector.set_column("Jet_select", self.getloose_jets) # all in base processor
        selector.set_column("PfCands", self.pfcand_valid)
        selector.set_column("Jet_lead_pfcand", partial(self.get_matched_pfCands, match_object="Jet_select", dR=0.4))
        selector.set_column("Jet_select", self.set_jet_dxy)

        selector.add_cut("atleast_two_loose_jets", self.has_two_jets)

        selector.set_column("sum_jj", self.sum_jj)
        selector.set_multiple_columns(self.mt_jets)
        selector.set_column("dphi_jet1_jet2", self.dphi_jet1_jet2)
        selector.set_column("dr_jet1_jet2", self.dr_jet1_jet2)

        selector.add_cut("dphi_min_cut", self.dphi_min_cut)
        selector.set_column("mt2_j1_j2_MET", self.get_mt2)
        selector.set_column("binning_schema", self.binning_schema)

        selector.set_multiple_columns(self.set_njets_pass)
        if self.config["compute_systematics"] and is_mc and self.propagate_eff_factors:
            selector.add_cut("signal_eff_sfs", partial(self.signal_eff_unc, dsname=dsname))
        if self.config["predict_yield"] and not is_mc:
            selector.set_multiple_columns(partial(self.predict_yield, weight=selector.systematics["weight"]))

        selector.add_cut("atleast_two_loose_jets_before_trigger", self.has_two_jets)
        selector.set_column("Jet_selPF", self.jet_selection_PFlow_isojets)
        # selector.add_cut("atleast_one_pf_jet", self.has_pflow_jet)

        selector.set_multiple_columns(self.Trigger_categories, all_cuts=True)
        selector.set_cat("trigger_regions", set(TRG_COLS), safe=False)

        selector.add_cut("atleast_two_loose_jets_after_trigger", self.has_two_jets, categories=TRIGGER_CATEGORIES)

        selector.set_column("Jet_select", self.gettight_jets, categories=TRIGGER_CATEGORIES)
        selector.add_cut("two_tight_jets", self.has_two_jets, categories=TRIGGER_CATEGORIES)

    # INC IS THE COMMON DENOMINATOR- ALL EVENTS
    # INC_PFJET IS THE DENOMINATOR FOR PFMET TRIGGERS AS IT SELECTS ONE PF FLOW JET- MATCHING THE HLT REQUIREMENT


    @zero_handler
    def mu_trigger_pass(self, data):
        return  data["HLT"]["IsoMu24"]

    @zero_handler
    def muons_tag(self, data):
        muons = data["Muon"]
        is_good = (
            (muons.pt > self.config["muon_pt_min"])
            & (muons.eta < self.config["muon_eta_max"])
            & (muons.eta > self.config["muon_eta_min"])
            & (muons[self.config["muon_ID"]] == 1)
            & (muons.pfIsoId >= self.config["muon_pfIsoId"])
            & (abs(muons.dxy) <= self.config["muon_absdxy"])
            & (abs(muons.dz) <= self.config["muon_absdz"])
        )
        return muons[is_good]

    @zero_handler
    def single_muon_tag_cut(self, data):
        return ak.num(data["Muon_tag"]) == 1

    @zero_handler
    def lead_pass_trigger(self, data):
        lead_muons = data["Muon_tag"][:, :1]
        trig_muons = data["TrigObj"]
        trig_muons = trig_muons[
            (abs(trig_muons.id) == 13)
            & (trig_muons.filterBits >= 8)
        ]
        matches, dRlist = lead_muons.nearest(trig_muons, return_metric=True, threshold=0.2)
        has_matched = ~ak.is_none(matches, axis=1)
        return has_matched[:, 0]  # since lead_muons has form: [ [muon1], [muon2], ....]
    
    @zero_handler
    def get_muon_sfs(self, data, is_mc):
        weight = np.ones(len(data))
        if is_mc:
            muons = data["Muon_tag"]
            id_iso_sfs, systematics = \
                self.muon_sfs(muons, sfs_name_config="muon_sf")
            weight *= ak.to_numpy(id_iso_sfs)
            muon_leading = muons[:, :1]  # trigger_sfs are applied only to leading muon
            mu_trigger_sfs, systematics_trig = \
                self.muon_sfs(muon_leading, sfs_name_config="muon_sf_trigger")
            weight *= ak.to_numpy(mu_trigger_sfs)
            systematics.update(systematics_trig)
            return weight, systematics
        else:
            return weight
    
    @zero_handler
    def muons_veto(self, data):
        muons = data["Muon"]

        is_good = (
            (muons.pt > self.config["muon_veto_pt_min"])
            & (muons.eta < self.config["muon_veto_eta_max"])
            & (muons.eta > self.config["muon_veto_eta_min"])
            & (muons[self.config["muon_veto_ID"]] == 1)
            & (muons.pfIsoId >= self.config["muon_veto_pfIsoId"])
        )

        is_tag = (
            (muons.pt > self.config["muon_pt_min"])
            & (muons.eta < self.config["muon_eta_max"])
            & (muons.eta > self.config["muon_eta_min"])
            & (muons[self.config["muon_ID"]] == 1)
            & (muons.pfIsoId >= self.config["muon_pfIsoId"])
            & (abs(muons.dxy) <= self.config["muon_absdxy"])
            & (abs(muons.dz) <= self.config["muon_absdz"])
        )

        return muons[(is_good & (~is_tag))]


# ---------------------- jet selections - to match baseline region ----------------------

    @zero_handler
    def jet_selection_isojets(self, data):
        jets = data["JetCHS"]

        # Apply jet kinematic selection, pass as argument
        jets = jets[
            (self.config["jet_eta_min"] < abs(jets.eta))
            & (abs(jets.eta) < self.config["jet_eta_max"])
            & (self.config["jet_pt_min"] < jets.pt)
        ]

        muons = data["Muon_tag"]

        # Calculate delta R between every jet and every muon
        mu_b = muons[:, None, :]

        deta = jets.eta[:, :, None] - mu_b.eta
        dphi = (jets.phi[:, :, None] - mu_b.phi + np.pi) % (2 * np.pi) - np.pi

        dR = np.sqrt(deta**2 + dphi**2)

        # Keep jets with NO muon within the veto cone
        has_muon_match = ak.any(
            dR < self.config["tag_muon_veto_dR"],
            axis=-1
        )

        isoJets = jets[~has_muon_match]

        return isoJets

    @zero_handler
    def jet_selection_PFlow_isojets(self, data):
        jets = data["Jet"]

        # Apply jet kinematic selection
        jets = jets[
            (self.config["jet_eta_min"] < abs(jets.eta))
            & (abs(jets.eta) < self.config["jet_eta_max"])
            & (self.config["jet_pt_min"] < jets.pt)
            & (jets.neHEF < 0.90)
            & (jets.neEmEF < 0.99)
            & (jets.nConstituents >= 1)
            & (
                (abs(jets.eta) >= 2.5)
                | (
                    (jets.chHEF > 0)
                    & (jets.chEmEF < 0.99)
                    & (jets.chMultiplicity > 0)
                )
            )
        ]

        muons = data["Muon_tag"] 

        # Calculate delta R between every jet and every muon
        mu_b = muons[:, None, :]

        deta = jets.eta[:, :, None] - mu_b.eta
        dphi = (jets.phi[:, :, None] - mu_b.phi + np.pi) % (2 * np.pi) - np.pi

        dR = np.sqrt(deta**2 + dphi**2)

        # Keep jets with NO muon within the veto cone
        has_muon_match = ak.any(
            dR < self.config["tag_muon_veto_dR"],
            axis=-1
        )

        isoJets = jets[~has_muon_match]

        return isoJets

    @zero_handler
    def jet_basis(self, data):
        jets = data["Jet_select"]
        n_before = ak.num(jets, axis=1)
        logger.info(
            f"Selecting CHS jets: "
            f"exactly 2 = {ak.sum(n_before == 2)}, "
            f">=2 = {ak.sum(n_before >= 2)}"
        )
        return jets

    @zero_handler
    def jet_basis_PFlow(self, data):
        jets = data["Jet"]
        n_before = ak.num(jets, axis=1)
        logger.info(
            f"Selecting PF jets: "
            f"exactly 2 = {ak.sum(n_before == 2)}, "
            f">=2 = {ak.sum(n_before >= 2)}"
        )
        return jets

