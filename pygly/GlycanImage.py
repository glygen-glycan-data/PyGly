from . import JavaProgram
from . GlycanFormatter import GlycoCTFormat
import sys

try:
  basestring
except NameError:
  basestring = str

class GlycanImageError(RuntimeError):
    def __init__(self,message="Glycan image generation error."):
        super().__init__(message)

class GlycanImageTimeout(GlycanImageError):
    def __init__(self):
        super().__init__("Glycan image generation timeout.")

class GlycanImageBadWURCS(GlycanImageError):
    def __init__(self,error=""):
        self.error = error
        if error:
            message = f"Glycan image WURCS parse error: {error}."
        else:
            message = "Glycan image WURCS parse error."
        super().__init__(message)

class GlycanImageBadGlycoCT(GlycanImageError):
    def __init__(self,error=""):
        self.error = error
        if error:
            message = f"Glycan image GlycoCT parse error: {error}."
        else:
            message = "Glycan image GlycoCT parse error."
        super().__init__(message)

class GlycanImage(object):

    GlycanBuilder2="GlycanBuilderImage"
    Glycowork="GlycoworkImage"

    def __init__(self):
        self._scale = 1.0
        self._orientation = "RL"
        self._fucupright = True
        self._display = "normalinfo"
        self._notation = "snfg"
        self._redend = True
        self._format = "png"
        self._opaque = True
        self._force = False
        self._verbose = True
        self.fmt = GlycoCTFormat()
        self._drawer = self.GlycanBuilder2
        
    def program(self,value=None):
        if value == None:
            if self._drawer == self.GlycanBuilder2:
                return "GlycanBuilder2"
            elif self._drawer == self.Glycowork:
                return "Glycowork"
            else:
                raise RuntimeError
        if value in ("GlycanBuilder2","Glycowork"):
            value = getattr(self,value)
        assert value in (self.GlycanBuilder2,self.Glycowork)
        self._drawer = value

    def scale(self,value=None):
        if value == None:
            return self._scale
        self._scale=float(value)

    def reducing_end(self,value=None):
        if value == None:
            return self._redend
        self._redend=bool(value)

    def notation(self,value=None):
        if value == None:
            return self._notation
        self._notation=value

    def format(self,value=None):
        if value == None:
            return self._format
        self._format=value

    def orientation(self,value=None):
        if value == None:
            return self._orientation
        self._orientation=value

    def fucupright(self,value=None):
        if value == None:
            return self._fucupright
        self._fucupright=value

    def display(self,value=None):
        if value == None:
            return self._display
        self._display=value

    def opaque(self, value=None):
        if value == None:
            return self._opaque
        self._opaque=value

    def force(self, value=None):
        if value == None:
            return self._force
        self._force=value

    def verbose(self, value=None):
        if value == None:
           return self._verbose
        self._verbose = value

    def set(self,key,value):
        if not hasattr(self,key):
            raise KeyError(key)
        getattr(self,key)(value)

    def get(self,key):
        if not hasattr(self,key):
            raise KeyError(key)
        return getattr(self,key)()

    def writeImage(self,glycan,filename):
        glystr = glycan
        if not isinstance(glystr,basestring):
            glystr = self.fmt.toStr(glycan)
        imageWriter = getattr(JavaProgram,self._drawer)(glystr,
                                   filename,
                                   format=self._format,
                                   force=str(self._force).lower(),
                                   scale=self._scale,
                                   redend=str(self._redend).lower(),
                                   orient=self._orientation,
                                   fucupright=str(self._fucupright).lower(),
                                   display=self._display,
                                   notation=self._notation,
                                   opaque=str(self._opaque).lower(),
                                   verbose=self._verbose)
        try:
            output = imageWriter().decode()
        except JavaProgram.TimeoutError as e:
            raise GlycanImageTimeout from e
        if output.strip():
            badseq = imageWriter.bad_sequence_output(output)
            if badseq[0] is not None:
                if badseq[0] == "WURCS":
                    raise GlycanImageBadWURCS(badseq[1])
                elif badseq[0] == "GlycoCT":
                    raise GlycanImageBadGlycoCT(badseq[1])
                else:
                    raise GlycanImageError
            elif not imageWriter.expected_output(output) and self._verbose:
               print(f"Unexpected output from {self._drawer}: {output}",file=sys.stderr)
        return
