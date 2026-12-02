#ifndef PARALLEL_AUX_H
#define PARALLEL_AUX_H

#include <stdint.h>

#define _GNU_SOURCE

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

struct queue_item{
    char *contents;
    struct queue_item* next;
};

struct queue_root{
    struct queue_item* head;
    struct queue_item* tail;
    int size;
    size_t total_to_wrt;
};

/*extern struct queue_root *queue;
extern pthread_mutex_t lock;
extern size_t total_buffer_written_per_rank;
extern size_t total_buffer_to_write_per_rank;
extern int alignment_finish;
*/

void init_queue(struct queue_root* queue);
void push_queue(struct queue_root* queue, char *contents);
char* pop_queue(struct queue_root* queue);
int size_queue(struct queue_root* queue);
size_t size_to_write_queue(struct queue_root* queue);

int mpi_allgather_size_t(const size_t *sendbuf, int count, size_t *recvbuf,
                         MPI_Comm comm);
int mpi_sum_size_t(const size_t *sendbuf, size_t *recvbuf, int root,
                   int all_ranks, MPI_Comm comm);
int mpi_bcast_size_t(size_t *buffer, size_t count, int root, MPI_Comm comm);
int mpi_transfer_size_t(size_t *buffer, size_t count, int peer, int tag,
                        int send, MPI_Comm comm);
int mpi_chunk_window_create(MPI_Win *win, int target, MPI_Comm comm);
int mpi_claim_chunk(MPI_Win win, int target, uint64_t *chunk);
int64_t *chunk_sequence_offsets(const size_t *first, const size_t *second,
                                size_t count);
void free_shared_index_metadata(bwaidx_t *index);

void init_goff(size_t *goff, MPI_File mpi_filed, size_t fsize,int numproc);
void find_process_starting_offset(size_t *goff, size_t size, char* file_to_read, int proc_num, int rank_num);
void find_process_starting_offset_mt(size_t *goff, size_t size, char* file_to_read, int proc_num, int rank_num, int nthreads);


void find_reads_size_and_offsets(size_t offset_in_file,
								size_t siz2read,
								char *file_to_read,
								size_t *p_local_num_reads,
								size_t *p_total_num_reads,
								size_t **local_read_offsets,
								int **local_read_size,
								size_t **local_read_bytes);
void find_chunks_info_trim(	size_t *begin_offset_chunk,
				size_t *begin_offset_chunk_2,
				size_t *chunk_size,
				size_t *chunk_size_2,
				size_t *reads_in_chunk,
				size_t *reads_in_chunk_2,
				int *local_read_size,
				int *local_read_size_2,
				size_t *local_read_bytes,
				size_t *local_read_bytes_2,
				size_t *local_read_offsets,
				size_t *local_read_offsets_2,
				int rank_num,
				int proc_num,
				size_t local_num_reads,
				size_t local_num_reads_2,
				off_t maxsiz,
				size_t *chunk_count);

void find_chunks_info(  size_t *begin_offset_chunk,
			size_t *chunk_size,
			size_t *reads_in_chunk,
			int *local_read_size,
			size_t *local_read_bytes,
			size_t *local_read_offsets,
			int rank_num,
			int proc_num,
			size_t local_num_reads,
			off_t maxsiz,
			size_t *chunk_count);

void map_indexes(char *file_map, int *count, bwaidx_t *indix, int *ignore_alt, MPI_Win *win_shr, char* shared_mem);
void create_sam_header(char *file_out, bwaidx_t *indix, int *count, char *hdr_line, char *rg_line, char *pg_line);

int getChr(char *str, char *chrNames[], int nbchr, char *tmp_chr);
void create_sam_header_by_chr_file(char *file_out[], 
		bwaidx_t *indix, int *count, char *hdr_line, char *rg_line, char *pg_line, int rank_num);

void *compress_and_write_bam_thread(void *threadarg);
void *compress_and_write_bgzf_thread(void *threadarg);
void *write_sam_thread_by_chr_single(void *threadarg);
void *compress_thread(void *threadarg);
void *compress_thread_by_chr(void *threadarg);
void *compress_thread_by_chr_single(void *threadarg);
void *call_fixmate(void *threadarg);
void *copy_local_read_info_mt(void *thread_arg);
void *find_reads_number_mt(void *thread_arg);
void *find_reads_size_and_offsets_mt(void *thread_arg);
void *copy_buffer_write_thr(void *thread_arg);
void compute_buffer_size_thr(void *thread_arg);
void create_bam_header(char *file_out, bwaidx_t *indix, int *count, 
			char *hdr_line, char *rg_line, char *pg_line, int compression_level);
void create_bam_header_by_chr_file(char *file_out[], bwaidx_t *indix, int *count, 
				   char *hdr_line, char *rg_line, char *pg_line, int rank_num, int compression_level, int dofixmate);
void *copy_buffer_thr(void *thread_arg);
void *write_sam_mt(void *thread_arg);

void *pread_fastq_chunck(void *thread_arg );


/****************************************
 *  
 *       Thread Structures and functions
 *  
 ****************************************/

struct thread_data
{
        int  job_rank;
        int  thread_id;
        int  total_thread;
        int  total_lines;
        size_t total_reads;
        int start_index_seqs;
        int final_index_seqs;
        bseq1_t *seqs_thr;
        bwaidx_t *indix_thr;
};

struct thread_data_compress
{
        int  job_rank;
        int  thread_id;
        int  total_thread;
        size_t total_reads;
        MPI_File fh_out;
        bseq1_t *seqs_thr;
        uint8_t *compressed_buffer_thread;
        int comp_level;
        size_t thr_comp_sz;
};

struct thread_data_compress_by_chr
{
        int  job_rank;
        int  thread_id;
        int  total_thread;
	bwaidx_t *indix_thr;
        size_t total_sam_line;
        int comp_level;
        char **start_addr;
	int *add_in_disc;
        int *line_size_to_cpy;
        int *sam_buff_dest;
        int incrmnt;
        MPI_File *fh_out;
};

struct thread_data_compress_by_chr_single
{
        int  job_rank;
        int  thread_id;
        int  total_thread;
        bwaidx_t *indix_thr;
        size_t total_sam_line;
        int comp_level;
        char **start_addr;
        int *line_size_to_cpy;
        int *sam_buff_dest;
        int incrmnt;
        MPI_File *fh_out;
};


//struct used to find started offset of rank and threads in fastq 
struct struct_data_thread{
    bseq1_t *seqs_thr;
    int begin_index;
    int thread_id;
    int end_index;
    char *buffer_out; 
    size_t size_thr;
    size_t buffer_written;
    size_t chunck_number;
    MPI_Request *request;
    MPI_File file_desc;
    
};

struct struct_data_thread_1{
            size_t offset_in_file_mt;
            size_t size2read_mt;
            char   *file_r1_mt;
            size_t *local_num_reads_mt;
            size_t *total_num_reads_mt;
            int proc_num_mt;
            int rank_num_mt;
            int thread_num_mt;
};

//struct used to find read size, offset, and bytes in multithread
struct struct_data_thread_2{
            size_t offset_in_file_mt;
            size_t size2read_mt;
            char   *file_r1_mt;
            size_t total_num_read;
            size_t *local_read_offsets_mt;
            int    *local_read_size_mt;
            size_t *local_read_bytes_mt;
            size_t *local_read_offsets;
            int    *local_read_size;
            size_t *local_read_bytes;
            size_t previous_read_num;
            int proc_num_mt;
            int rank_num_mt;
            int thread_num_mt;
};

struct struct_pread_fastq{

            int total_thread;
            int thread_id;
            int job_rank;
            size_t offset;
            size_t size;
            char *buffer;
            MPI_File fd;
};

#endif
