# Problem 8 Report

Initial condition used: `theta0 = 0.1 rad`, `thetaDot0 = 0 rad/s`.

In Problem 8, only angular position is penalized. Angular velocity is still measured and used in feedback, but it is not weighted in the cost.

## Results

| Case | Change | Closed-loop `J` | Open-loop `J_open` | Main difference |
| --- | --- | ---: | ---: | --- |
| `baseline_position_only` | none | 0.822549 | 10.100000 | Reference case for P8 |
| `high_position_weight_position_only` | larger `alpha` | 2.390125 | 50.100000 | Stronger correction of angle error |
| `low_control_penalty_position_only` | smaller `rho` | 0.390352 | 10.100000 | Most aggressive control, lowest closed-loop cost |
| `high_control_penalty_position_only` | larger `rho` | 2.104409 | 10.100000 | Weakest control, highest closed-loop cost among tested cases |
| `high_terminal_position_weight_position_only` | larger `gamma` | 0.822549 | 10.500000 | Almost no visible change from baseline |

## Findings

- In every case, closed-loop performs much better than open-loop.
- The biggest change again came from `rho`, the control penalty.
- Smaller `rho` made the controller more aggressive and gave the best result.
- Larger `rho` made the controller more conservative and gave the worst result among the tested P8 cases.
- Larger `alpha` made the controller push harder on angle error.
- Larger `gamma` did not change much for this setup.
- Compared with the original Problem 5 baseline, the P8 baseline cost is slightly lower because angular velocity is no longer penalized in the cost.

## Overall

For Problem 8, the controller still uses both measured states, but the cost only cares about angular position. The same general tuning trend remains: `rho` has the strongest effect, and the closed-loop system is clearly better than the open-loop system in all tested cases.
