// Shared WFA2 configuration for the candidate fallback.
#include "utils/commons.h"
#include "wavefront/wavefront_align.h"
void* make_wfa(int x,int o,int e,int o2,int e2){
    wavefront_aligner_attr_t a=wavefront_aligner_attr_default;
    a.memory_mode=wavefront_memory_ultralow;
    a.alignment_scope=compute_alignment;
    a.alignment_form.span=alignment_end2end;
    a.heuristic.strategy=wf_heuristic_none;
    a.system.max_num_threads=1;
    if (e2) {
        a.distance_metric=gap_affine_2p;
        a.affine2p_penalties.match=0;
        a.affine2p_penalties.mismatch=x;
        a.affine2p_penalties.gap_opening1=o;
        a.affine2p_penalties.gap_extension1=e;
        a.affine2p_penalties.gap_opening2=o2;
        a.affine2p_penalties.gap_extension2=e2;
    } else {
        a.distance_metric=gap_affine;
        a.affine_penalties.match=0;
        a.affine_penalties.mismatch=x;
        a.affine_penalties.gap_opening=o;
        a.affine_penalties.gap_extension=e;
    }
    wavefront_aligner_t *wf=wavefront_aligner_new(&a);

    return wf;
}
int run_wfa(void* obj,const char* a,int n,const char* b,int m,char** data,int* length){
    wavefront_aligner_t* wf=obj;
    if(wavefront_align(wf,a,n,b,m)!=WF_STATUS_ALG_COMPLETED)return -1;
    *data=wf->cigar->operations+wf->cigar->begin_offset;
    *length=wf->cigar->end_offset-wf->cigar->begin_offset;
    return -wf->cigar->score;
}
void free_wfa(void* obj){wavefront_aligner_delete(obj);}
