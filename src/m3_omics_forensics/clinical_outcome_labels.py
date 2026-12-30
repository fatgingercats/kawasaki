def gse18606_acute_ivig_label(treatment_category: str) -> str:
    text = str(treatment_category or "")
    if text == "IVIG non responder_Acute":
        return "IVIG_resistant"
    if text == "IVIG responder_Acute":
        return "IVIG_responsive"
    return "unlabeled"


def gse48498_pretreatment_ivig_label(treatment: str) -> str:
    text = str(treatment or "")
    if text == "untreated (pre-IFX treatment)":
        return "IVIG_resistant"
    if text == "untreated (pre-IVIG treatment)":
        return "IVIG_responsive"
    return "unlabeled"
