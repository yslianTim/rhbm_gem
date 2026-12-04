"""Common CNO/Other evaluation metrics for controlled policy comparisons."""
from collections import Counter

KNOWN = ("C", "N", "O")
TRUTH = (*KNOWN, "Other")
PREDICTED = (*KNOWN, "Unknown", "Ambiguous", "Unavailable")


def divide(numerator, denominator):
    return numerator / denominator if denominator else None


def evaluate(pairs):
    cells = Counter()
    excluded = 0
    for truth, prediction in pairs:
        if truth in ("", "?", "UNKNOWN", "Unknown"):
            excluded += 1
        else:
            cells[truth if truth in KNOWN else "Other", prediction] += 1
    per_class = {}
    total = sum(cells.values())
    for truth, positive in zip(TRUTH, PREDICTED):
        tp = cells[truth, positive]
        support = sum(cells[truth, column] for column in PREDICTED)
        selected = sum(cells[row, positive] for row in TRUTH)
        tn = total - support - selected + tp
        recall = divide(tp, support)
        specificity = divide(tn, total - support)
        per_class[truth] = dict(support=support, recall=recall, precision=divide(tp, selected),
                                balanced_accuracy=None if recall is None or specificity is None
                                else (recall + specificity) / 2, accuracy=divide(tp + tn, total))

    known = sum(per_class[x]["support"] for x in KNOWN)
    other = per_class["Other"]["support"]
    correct = sum(cells[x, x] for x in KNOWN)
    accepted = sum(cells[row, column] for row in KNOWN for column in KNOWN)
    false_accept = sum(cells["Other", column] for column in KNOWN)
    known_recalls = [per_class[c]["recall"] for c in KNOWN]
    macro_recalls = (*known_recalls, per_class["Other"]["recall"])
    ambiguous = sum(cells[x, "Ambiguous"] for x in TRUTH)
    unavailable = sum(cells[x, "Unavailable"] for x in TRUTH)
    return dict(
        ground_truth=list(TRUTH), predictions=list(PREDICTED),
        matrix=[[cells[truth, prediction] for prediction in PREDICTED] for truth in TRUTH],
        per_class=per_class, excluded=excluded, known=known, other=other,
        known_coverage=divide(accepted, known), known_effective_accuracy=divide(correct, known),
        known_balanced_accuracy=sum(known_recalls) / 3 if None not in known_recalls else None,
        known_false_rejection=divide(sum(cells[x, "Unknown"] for x in KNOWN), known),
        unknown_recall=per_class["Other"]["recall"], unknown_precision=per_class["Other"]["precision"],
        unknown_false_acceptance=divide(false_accept, other),
        overall_effective_accuracy=divide(correct + cells["Other", "Unknown"], total),
        overall_balanced_accuracy=sum(macro_recalls) / 4 if None not in macro_recalls else None,
        accepted_only_accuracy=divide(correct, accepted + false_accept),
        ambiguous_rate=divide(ambiguous, total), unavailable_rate=divide(unavailable, total))
