-- At contact, both conditions for lowering the upper cut pass to the lower cut.
theorem contact (leftLow leftHigh cut rightLow rightHigh length rest : Int)
    (hl : leftLow ≤ leftHigh) (hr : rightLow ≤ rightHigh)
    (slope : cut - leftLow ≤ length)
    (full : cut - leftHigh = length) (hole : rightHigh - cut < rest) :
    cut - leftLow = length ∧ rightLow - cut < rest := by
  omega
