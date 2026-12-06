# Vibration Trend Classification and Onset Estimation

A pure-stdlib Python entry that classifies an irregularly sampled vibration
series and estimates when its baseline changed, if it ever did.

It first separates inactive floor readings from active ones, drops isolated
sensor glitches, and applies the insufficient-data rules (too few active
readings, or too short an active span). Then it tracks the baseline with a
rolling median of the log amplitudes, watches for a sustained departure
above a robust threshold built from the early window, and tells the three
change shapes apart: a level that keeps climbing is a sustained rise, a
level that settles on a new plateau is a step, and an elevation that falls
back to the old baseline is a spike with recovery. The reported onset is
refined back to the first clearly elevated raw reading so a step is dated
when it actually starts, not when the smoother catches up.

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Buruhcrypto777/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Buruhcrypto777/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
