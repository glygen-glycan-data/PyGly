
from __future__ import print_function

from tempfile import mkstemp
import os,sys,re,os.path,time
from subprocess import Popen, PIPE, STDOUT
import threading

class TimeoutError(RuntimeError):
    pass

class PopenTimeout(threading.Thread):
    def __init__(self, *args, **kwargs):
        threading.Thread.__init__(self)
        self.timeout = None
        if kwargs.get('timeout') != None:
            self.timeout = kwargs['timeout']
            del kwargs['timeout']
        self.args = args
        self.kwargs = kwargs
        self.p = None
        self.retval = None
        self.start()
        while self.p == None:
            time.sleep(.1)

    def run(self):
        self.p = Popen(*self.args,**self.kwargs)
        self.retval = self.p.wait()

    def wait(self):
        self.join(self.timeout)
        if self.is_alive():
            self.p.kill()
            self.join()
            return -9
        return self.retval

class BinProgram(object):

    def __init__(self,verbose=False,wait=True,stdout=False,timeout=None):
        self.verbose = verbose
        self.wait = wait
        self.stdout = stdout
        self.timeout = timeout
    
    def __call__(self):
        cmd = '%s %s'%(self.findbin(),self.args())
        if self.verbose:
            print("Executing: "+cmd, file=sys.stderr)
        starttime = time.time()
        if self.stdout:
            proc = PopenTimeout(cmd,
                                stdin=PIPE,stdout=PIPE,stderr=STDOUT,
                                shell=(sys.platform!="win32"),
                                timeout=self.timeout)
        else:
            proc = PopenTimeout(cmd,
                                stdin=PIPE,
                                shell=(sys.platform!="win32"),
                                timeout=self.timeout)
        proc.p.stdin.write(self.stdin().encode())
        proc.p.stdin.close()
        if self.wait == False:
            return
        if type(self.wait) in (int,float):
            time.sleep(self.wait)
            return
        retval = proc.wait()
        if retval == -9:
            if self.verbose:
                print("Process killed after %s seconds"%(self.timeout,),file=sys.stderr)
        else:
            if self.verbose:
                print("Process completed after %s seconds"%(round(time.time()-starttime,1),),file=sys.stderr)
        if self.stdout:
            return proc.p.stdout.read()
        return (retval==0)

    def stdin(self):
        return ""
    
    def findbin(self):
        bindir = __file__

        while not os.path.isdir(bindir):
            bindir,dummy = os.path.split(bindir)

        curdir = bindir
        prog = self.main
        if os.path.exists(prog) and os.access(prog, os.X_OK):
            return prog
        prog1 = os.path.join(curdir,prog)
        if os.path.exists(prog1) and os.access(prog1, os.X_OK):
            return prog1
        curdir = os.path.join(curdir,'..')
        prog1 = os.path.join(curdir,prog)
        if os.path.exists(prog1) and os.access(prog1, os.X_OK):
            return prog1
        curdir = os.path.join(curdir,'lib')
        prog1 = os.path.join(curdir,prog)
        if os.path.exists(prog1) and os.access(prog1,os.X_OK):
            return prog1


class JavaProgram(object):

    def __init__(self,verbose=False,wait=True,stdout=False,javaw=(sys.platform=="win32"),timeout=None):
        self.verbose = verbose
        self.wait = wait
        self.java = 'javaw' if javaw else 'java'
        self.stdout = stdout
        self.timeout = timeout
    
    def __call__(self):
        if 'JAVA_HOME' in os.environ:
            prefix = os.environ['JAVA_HOME']
            java = os.path.join(prefix,'bin',self.java)
        else:
            java = self.java
        cmd = '"%s" -cp "%s" %s %s'%(java,self.classpath(),self.main,self.args())
        if self.verbose:
            print("Executing: "+cmd, file=sys.stderr)
        starttime = time.time()
        if self.stdout:
            proc = PopenTimeout(cmd,
                                stdin=PIPE,stdout=PIPE,stderr=STDOUT,
                                shell=(sys.platform!="win32"),
                                timeout=self.timeout)
        else:
            proc = PopenTimeout(cmd,
                                stdin=PIPE,
                                shell=(sys.platform!="win32"),
                                timeout=self.timeout)
        proc.p.stdin.write(self.stdin().encode())
        proc.p.stdin.close()
        if self.wait == False:
            return
        if type(self.wait) in (int,float):
            time.sleep(self.wait)
            return
        retval = proc.wait()
        if retval == -9:
            if self.verbose:
                print("Process killed after %s seconds"%(self.timeout,),file=sys.stderr)
            raise TimeoutError()
        else:
            if self.verbose:
                print("Process completed after %s seconds"%(round(time.time()-starttime,1),),file=sys.stderr)
        if self.stdout:
            return proc.p.stdout.read()
        return (retval==0)

    def stdin(self):
        return ""

    def classpath(self):
        classpath = self.findlibs()
        cpsep = ':' if (sys.platform!="win32") else ';'
        classpath = cpsep.join(classpath)
        return classpath

    def findlibs(self):
        bindir = __file__

        while not os.path.isdir(bindir):
            bindir,dummy = os.path.split(bindir)

        found_libs = []
        for l in map(lambda l: l+".jar",self.libs.split()):
            curdir = bindir
            l1 = os.path.join(curdir,l)
            if os.path.exists(l1):
                found_libs.append(l1)
                continue
            curdir = os.path.join(curdir,'..')
            l1 = os.path.join(curdir,l)
            if os.path.exists(l1):
                found_libs.append(l1)
                continue
            curdir = os.path.join(curdir,'lib')
            l1 = os.path.join(curdir,l)
            if os.path.exists(l1):
                found_libs.append(l1)
                continue
            raise RuntimeError("Can't find library %s"%l)

        return found_libs
        
class GlycoCT2Image(JavaProgram):
    libs = """
              GlycoCT2ImageBundle
           """
    main = "GlycoCT2Image"

    def __init__(self,glycoctstr,outfile,verbose=False,timeout=15,**kw):
        super(GlycoCT2Image,self).__init__(verbose=verbose,wait=True,stdout=(not verbose),timeout=timeout)
        self.kwargs = kw
        self.glycoctstr = glycoctstr
        self.outfile = outfile

    def args(self):
        theargs = []
        for k,v in self.kwargs.items():
            theargs.append(k)
            theargs.append(v)
        theargs.append("out")
        theargs.append(self.outfile)
        theargs.append("-")
        return " ".join(map(str,theargs))

    def stdin(self):
        return self.glycoctstr

class GWBFormatter(JavaProgram):
    libs = """
              GlycoCT2ImageBundle
           """
    main = "GlycoCT2GWB"

    def __init__(self,glycoctstr,verbose=False,**kw):
        super(GWBFormatter,self).__init__(verbose=verbose,wait=True,stdout=True,timeout=10)
        self.glycoctstr = glycoctstr

    def args(self):
        return "-"

    def stdin(self):
        return self.glycoctstr

class GlycanBuilderImage(JavaProgram):
    libs = """
              GlycanBuilder2
           """
    main = "GlycanImageCmdline"
    valid_options = "format scale redend orient notation display opaque force fucupright".split()

    def __init__(self,glycoctstr,outfile,verbose=False,timeout=15,**kw):
        super(GlycanBuilderImage,self).__init__(verbose=verbose,wait=True,stdout=True,timeout=timeout)
        self.kwargs = kw
        self.glycoctstr = glycoctstr
        self.outfile = outfile

    def args(self):
        theargs = []
        for k,v in self.kwargs.items():
            if k in self.valid_options:
                theargs.append(k)   
                theargs.append(v)
        theargs.append("out")
        theargs.append(self.outfile)
        theargs.append("-")
        return " ".join(map(str,theargs))

    def stdin(self):
        return self.glycoctstr

    def bad_sequence_output(self,output):
        if 'readGlycan(WURCS): ' in output:
            return "WURCS",output.split('readGlycan(WURCS): ',1)[1].strip()
        if 'readGlycan(GlycoCT): ' in output:
            return "GlycoCT",output.split('readGlycan(GlycoCT): ',1)[1].strip()
        return None,None

    def expected_output(self,output):
        return ' -> ' in output

class GlycoworkImage(BinProgram):
    main = "/data/projects/GlyGen/glycowork/tools/.venv/bin/python"
    valid_options = "orient display format force".split()
    def __init__(self,glycoctstr,outfile,verbose=False,timeout=30,**kw):
        super(GlycoworkImage,self).__init__(verbose=verbose,wait=True,stdout=(not verbose),timeout=timeout)
        self.kwargs = kw
        self.glycoctstr = glycoctstr
        self.outfile = outfile

    def args(self):
        theargs = ["/data/projects/GlyGen/glycowork/tools/draw_glycan.py"]
        for k,v in self.kwargs.items():
            if k in self.valid_options:
                theargs.append(k)
                theargs.append(v)
        theargs.append("out")
        theargs.append(self.outfile)
        theargs.append("-")
        return " ".join(map(str,theargs))

    def stdin(self):
        return self.glycoctstr

