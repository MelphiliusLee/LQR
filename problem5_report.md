# Problem 5 Report

Initial condition used: `theta0 = 0.1 rad`, `thetaDot0 = 0 rad/s`.

## Results

| Case | Change | Closed-loop `J` | Open-loop `J_open` | Main difference |
| --- | --- | ---: | ---: | --- |
| `baseline` | none | 0.885629 | 10.100000 | Reference case |
| `high_position_weight` | larger `alpha` | 2.507694 | 50.100000 | Stronger correction of angle error |
| `high_velocity_weight` | larger `beta` | 1.319526 | 10.100000 | More damping on angular velocity |
| `low_control_penalty` | smaller `rho` | 0.519842 | 10.100000 | Most aggressive control, lowest closed-loop cost |
| `high_control_penalty` | larger `rho` | 2.128691 | 10.100000 | Weakest control, highest closed-loop cost among tested cases |
| `high_terminal_position_weight` | larger `gamma` | 0.885629 | 10.500000 | Almost no visible change from baseline |

## Findings

- In every case, closed-loop performs much better than open-loop.
- The biggest change came from `rho`, the control penalty.
- Smaller `rho` made the controller more aggressive and gave the best closed-loop result.
- Larger `rho` made the controller more conservative and gave the worst closed-loop result among the tested cases.
- Larger `alpha` made the controller react more strongly to angle error.
- Larger `beta` made the controller react more strongly to angular velocity.
- Larger `gamma` did not change much for this setup, so the terminal weight was not very important here.

## Overall

The most important tuning parameter in these runs was `rho`. It changed the tradeoff between control effort and regulation speed the most. The closed-loop system was better than the open-loop system in all tested cases.