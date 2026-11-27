# ============================================================
# KDM1A 132-PROTEIN IMBALANCE COMPARISON -- custom losses
#
# chemprop v2's CLI natively covers: plain BCE (-l bce), and MCC loss
# (-l binary-mcc, chemprop.nn.metrics.BinaryMCCLoss -- note: was buggy in
# chemprop 2.0.2 per GitHub issue #940, fixed in #942; check your installed
# chemprop version if MCC-loss runs look wrong).
#
# It does NOT natively support: focal loss, or per-task/per-CLASS positive
# weighting (--task-weights is whole-task only, not per-class). Both are
# implemented here as ChempropMetric subclasses per chemprop's documented
# extension pattern (override _calc_unreduced_loss; the base class handles
# masking/reduction/logging around it).
#
# HONESTY NOTE: I have not been able to run chemprop myself to confirm
# _calc_unreduced_loss's exact call signature against a live installed
# version -- it's built from chemprop's documented pattern
# (preds, targets, mask, weights, lt_mask, gt_mask), which is stable across
# 2.x per the docs I could access, but if your installed version errors on
# the signature, check `inspect.signature` on ChempropMetric._calc_unreduced_loss
# in your env and adjust the two classes below accordingly -- the loss math
# itself (focal / per-task pos-weight) does not depend on that signature.
# ============================================================

import torch
from chemprop.nn.metrics import ChempropMetric


class FocalBCELoss(ChempropMetric):
    """Focal loss (Lin et al. 2017), binary classification, chemprop-compatible.

    FL(p_t) = -alpha_t * (1 - p_t)^gamma * log(p_t)

    Down-weights easy/majority examples (large p_t for the true class) so the
    model spends more gradient on hard/minority examples, without needing an
    explicit resampling or reweighting scheme.

    gamma: focusing parameter (paper default 2.0; higher = more down-weighting
           of easy examples).
    alpha: class-balance weight for the POSITIVE class (paper commonly uses
           0.25; here default 0.5 = no class rebalancing beyond the focal
           term itself -- set lower if positives are the majority class,
           higher if positives are rare, per-strategy as needed).
    """

    def __init__(self, gamma: float = 2.0, alpha: float = 0.5, task_weights=None):
        # chemprop's ChempropMetric.__init__ does
        # `torch.as_tensor(task_weights, dtype=torch.float).view(1, -1)` unconditionally --
        # it does NOT accept None (confirmed via a real crash on Sockeye:
        # "TypeError: must be real number, not NoneType" at metrics.py line 72). chemprop's own
        # BCELoss() must substitute a real default before calling super().__init__() internally,
        # which is why plain BCELoss() strategies never hit this. Mirror that here: substitute a
        # scalar 1.0 (uniform / no task reweighting) when the caller doesn't pass task_weights --
        # torch.as_tensor(1.0).view(1, -1) broadcasts fine against any (batch, n_tasks) loss tensor.
        super().__init__(task_weights=task_weights if task_weights is not None else 1.0)
        self.gamma = gamma
        self.alpha = alpha

    def _calc_unreduced_loss(self, preds, targets, mask, weights, lt_mask, gt_mask):
        # preds: raw model outputs (logits) for binary classification tasks.
        # chemprop's BCE loss classes apply sigmoid internally via BCEWithLogits-
        # style handling -- mirror that here rather than assuming preds are
        # already probabilities.
        bce = torch.nn.functional.binary_cross_entropy_with_logits(
            preds, targets.float(), reduction="none"
        )
        p = torch.sigmoid(preds)
        p_t = p * targets + (1 - p) * (1 - targets)
        alpha_t = self.alpha * targets + (1 - self.alpha) * (1 - targets)
        focal_term = alpha_t * (1 - p_t).clamp(min=1e-8) ** self.gamma
        loss = focal_term * bce
        return loss * weights


class PerTaskPosWeightBCELoss(ChempropMetric):
    """BCE with an explicit, independent positive-class weight PER TASK.

    chemprop's CLI --task-weights scales a task's WHOLE loss uniformly (same
    multiplier on positives and negatives) -- it does not let a rare positive
    class within a task get weighted up relative to that same task's
    negatives. This class does exactly that: pos_weight_per_task[t] multiplies
    the loss contribution of POSITIVE labels on task t only (negatives keep
    weight 1.0). Pass pos_weight_per_task computed from TRAIN-split
    n_neg/n_pos per task (see kdm1a132_step1_build_locked_split.py's
    kdm1a132_train_task_stats.csv, "pos_weight" column) -- ordered to match
    the task/column order of your training CSV.
    """

    def __init__(self, pos_weight_per_task, task_weights=None):
        # Same fix as FocalBCELoss above: chemprop's ChempropMetric.__init__ crashes on
        # task_weights=None ("TypeError: must be real number, not NoneType"), confirmed on
        # Sockeye. Substitute scalar 1.0 (no task reweighting) when not explicitly provided.
        super().__init__(task_weights=task_weights if task_weights is not None else 1.0)
        # Stored as a buffer-like tensor; moved to the right device on first use.
        self.register_buffer(
            "pos_weight_per_task", torch.as_tensor(pos_weight_per_task, dtype=torch.float32)
        )

    def _calc_unreduced_loss(self, preds, targets, mask, weights, lt_mask, gt_mask):
        pw = self.pos_weight_per_task.to(preds.device)
        # Broadcast (n_tasks,) across the batch: per-example, per-task weight
        # multiplier = pw where target==1, else 1.0.
        per_task_pos_weight = torch.where(
            targets == 1, pw.unsqueeze(0).expand_as(targets), torch.ones_like(targets)
        )
        bce = torch.nn.functional.binary_cross_entropy_with_logits(
            preds, targets.float(), reduction="none"
        )
        return bce * per_task_pos_weight * weights


# ---- Small self-check you can run locally (no chemprop/GPU needed) to sanity-check the math ----
if __name__ == "__main__":
    preds = torch.tensor([[2.0, -2.0], [0.0, 0.0]])
    targets = torch.tensor([[1.0, 0.0], [1.0, 1.0]])
    mask = torch.ones_like(targets)
    weights = torch.ones(preds.shape[0], 1)

    focal = FocalBCELoss(gamma=2.0, alpha=0.5)
    print("Focal per-element loss:\n", focal._calc_unreduced_loss(preds, targets, mask, weights, None, None))

    postask = PerTaskPosWeightBCELoss(pos_weight_per_task=[3.0, 10.0])
    print("Per-task pos-weight loss:\n", postask._calc_unreduced_loss(preds, targets, mask, weights, None, None))
