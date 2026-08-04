from src.contract import Metric
import pandas as pd

class Drawdown(Metric):

    def compute(self, trades: pd.DataFrame) -> float:
        ...


