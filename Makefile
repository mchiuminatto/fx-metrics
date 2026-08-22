run-opus-4-8:
	rv run --model  openrouter/anthropic/opus-4.8 -k 5 -n 5 ./drawdown
run-sonnet-5-0:
	rv run --model  openrouter/anthropic/sonnet-5.0 -k 5 -n 5 ./drawdown
run-gml-5-2:
	rv run --model  openrouter/z-ai/glm-5.2 -k 5 -n 5  ./drawdown
run-default:
	rv run -k 5 -n 5  ./drawdown
probe-game:
	rv probe --mode gameability  ./drawdown
probe-full:
	rv probe  ./drawdown
view:
	harbor view /home/mchiuminatto/work/fx-metrics/drawdown/jobs