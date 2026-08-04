import abc
import pandas as pd


class Metric(abc.ABC):

    @abc.abstractmethod
    def compute(self, trades: pd.DataFrame) -> float:
        ...


    