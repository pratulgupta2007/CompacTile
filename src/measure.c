/* Measure an exec'd command from a small parent to avoid a Python fork RSS floor. */
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <sys/wait.h>
#include <sys/resource.h>
int main(int argc,char **argv){
    if(argc<3)return 2;
    pid_t child=fork();
    if(child<0)return 2;
    if(child==0){execvp(argv[2],argv+2);_exit(127);}
    struct rusage usage;int status;
    if(wait4(child,&status,0,&usage)!=child || !WIFEXITED(status))return 2;
    FILE *f=fopen(argv[1],"w");
    if(!f)return 2;
    fprintf(f,"%ld\n",usage.ru_maxrss);
    if(fclose(f)!=0)return 2;
    return WEXITSTATUS(status);
}
