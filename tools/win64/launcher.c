// Native Unicode GUI entry point. Do not consult PATH or the caller's working directory.
typedef unsigned long DWORD;
typedef unsigned short WCHAR;
typedef void *HANDLE;
typedef struct {
    DWORD cb;
    WCHAR *reserved, *desktop, *title;
    DWORD x, y, width, height, columns, rows, color, flags;
    unsigned short show, extra;
    void *data;
    HANDLE in, out, err;
} Startup;
typedef struct { HANDLE process, thread; DWORD pid, tid; } Process;
#define IMPORT __declspec(dllimport)
IMPORT DWORD GetModuleFileNameW(HANDLE,WCHAR *,DWORD);
IMPORT int CreateProcessW(const WCHAR *,WCHAR *,void *,void *,int,DWORD,void *,const WCHAR *,Startup *,Process *);
IMPORT DWORD WaitForSingleObject(HANDLE,DWORD);
IMPORT int GetExitCodeProcess(HANDLE,DWORD *);
IMPORT int CloseHandle(HANDLE);
IMPORT int MessageBoxW(HANDLE,const WCHAR *,const WCHAR *,unsigned);
IMPORT __declspec(noreturn) void ExitProcess(DWORD);
static Startup startup;
static Process child;
static WCHAR path[32768];
static WCHAR args[]=L"pythonw.exe -I -B -X utf8 -m anno_start";
static const WCHAR suffix[]=L"runtime\\pythonw.exe";

void start(void) {
    DWORD n=GetModuleFileNameW(0,path,32768), status=1;
    if (!n || n>=32768) goto fail;
    while(n && path[n-1]!='\\') --n;
    if (!n || n+sizeof(suffix)/2>=32768) goto fail;
    for (DWORD i=0;i<sizeof(suffix)/2;i++) path[n+i]=suffix[i];
    startup.cb=sizeof(startup);
    if (!CreateProcessW(path,args,0,0,0,0,0,0,&startup,&child)) goto fail;
    CloseHandle(child.thread);
    WaitForSingleObject(child.process,0xffffffff);
    GetExitCodeProcess(child.process,&status);
    CloseHandle(child.process);
    ExitProcess(status);
fail:
    MessageBoxW(0,L"Extract the entire ZIP to a local folder before opening AnnoStudio.exe.",L"AnnoStudio",0x10);
    ExitProcess(1);
}
