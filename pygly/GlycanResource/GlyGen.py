
from .GlyGenTS import GlyGenTS, GlyGenBetaTS
from .GlyGenWS import GlyGenWS

class GlyGen(GlyGenTS):
    def __init__(self,**kw):
        super(GlyGen,self).__init__(**kw)
        self.ws = GlyGenWS(**kw)

    def alltimeglycans(self):
        for acc in self.ws.query_alltime():
            yield acc

    def glycans_bytype(self,type):
         for acc in self.ws.glycans_bytype(type):
             yield acc

    def allglycans(self):
         for acc in self.ws.allglycans():
             yield acc

class GlyGenBeta(GlyGenBetaTS):
    pass
