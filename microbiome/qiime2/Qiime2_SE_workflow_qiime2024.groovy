// load configuration parameters from a json file 

import groovy.json.JsonSlurper

def params = new JsonSlurper().parseText(new File(args[0]).text)

 config {
   executor="lsf"
   queue="normal"  
   procs=8
   lsf_request_options="-M 1000 -P MCH"

   commands {             

      Qiim2ImportSingle {
        procs=4
        lsf_request_options="-M 10000  -P skl_lab -J ${params.prefix}_Qiim2ImportSingle"
      }

      Qiime2DemuxSummarize {
        procs=1
        lsf_request_options="-M 8000  -P skl_lab -J ${params.prefix}_Qiim2ImportSingle"
      }

      CutadaptTrimming {
        procs=12
        lsf_request_options="-M 12000  -P skl_lab -J ${params.prefix}_CutadaptTrimming"
      }

      CutadaptTrimmingStats {
        procs=1
        lsf_request_options="-M 8000  -P skl_lab -J ${params.prefix}_CutadaptTrimmingStats"
      }
    

      Dada2Denoising {
        procs=16
        lsf_request_options="-M 30000  -P skl_lab -J ${params.prefix}_Dada2Denoising"
      }

      Dada2DenoisingStats {
        procs=1
        lsf_request_options="-M 8000  -P skl_lab -J ${params.prefix}_Dada2DenoisingStats"
      }

      SummarizeFeatureTable {
        procs=1
        lsf_request_options="-M 8000  -P skl_lab -J ${params.prefix}_SummarizeFeatureTable"
      }

      AlphaRarification {
        procs=10
        lsf_request_options="-M 8000  -P skl_lab -J ${params.prefix}_AlphaRarification"
      }

      TaxomonyClassification {
        procs=16
        lsf_request_options="-M 15000  -P skl_lab -J ${params.prefix}_TaxomonyClassification"
      }

      ExportTaxonomy {
        procs=1
        lsf_request_options="-M 8000  -P skl_lab -J ${params.prefix}_ExportTaxonomy"
      }

      ExportASV {
        procs=1
        lsf_request_options="-M 4000  -P skl_lab -J ${params.prefix}_ExportASV"
      }

      ExportRepSeq {
        procs=1
        lsf_request_options="-M 4000  -P skl_lab -J ${params.prefix}_ExportRepSeq"
      }

      Picrust2 {
        procs=16
        lsf_request_options="-M 30000  -P skl_lab -J ${params.prefix}_Picrust2"
      }

      TaxaBarplot {
        procs=1
        lsf_request_options="-M 8000  -P skl_lab -J ${params.prefix}_TaxaBarplot"
      }

      TaxaBarplotRarefied {
        procs=1
        lsf_request_options="-M 8000  -P skl_lab -J ${params.prefix}_TaxaBarplotRarefied"
      }

      GenerateRootedTree {
        procs=10
        lsf_request_options="-M 8000  -P skl_lab -J ${params.prefix}_GenerateRootedTree"
      }

      CalcAlphaBetaDiversity {
        procs=2
        lsf_request_options="-M 8000  -P skl_lab -J ${params.prefix}_CalcAlphaBetaDiversity"
      }

      Notify {
        procs=1
        lsf_request_options="-M 1000  -P skl_lab -J ${params.prefix}_Notify"
      }
   }
 }


def loadQiime2 = """
  module load qiime2/2024.2_amplicon
"""

Qiim2ImportSingle = {
  produce("single-end-demux.qza"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      export TMPDIR="$params.temp_dir" &&
      qiime tools import 
        --type 'SampleData[SequencesWithQuality]' 
        --input-path $params.manifest 
        --output-path single-end-demux.qza 
        --input-format SingleEndFastqManifestPhred33V2 

    ""","Qiim2ImportSingle"
  }
}

Qiime2DemuxSummarize = {
  produce("single-end-demux.qzv"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      export TMPDIR="$params.temp_dir" &&
      qiime demux summarize --i-data single-end-demux.qza --p-n 500000 --o-visualization single-end-demux.qzv  && 
      qiime tools export 
        --input-path single-end-demux.qzv  
        --output-path exported_single-end-demux

    ""","Qiime2DemuxSummarize"
  }
}

CutadaptTrimming = {
  produce("trimmed-single-end-demux.qza"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      export TMPDIR="$params.temp_dir" &&
      qiime cutadapt trim-single 
        --i-demultiplexed-sequences single-end-demux.qza 
        --p-front $params.p_front_f 
        --p-error-rate $params.p_error_rate 
        --p-overlap $params.p_overlap 
        --p-minimum-length $params.p_minimum_length
        --p-cores $LSB_MAX_NUM_PROCESSORS
         --p-match-adapter-wildcards 
         --p-match-read-wildcards
        --o-trimmed-sequences trimmed-single-end-demux.qza
    ""","CutadaptTrimming"
  }
}


CutadaptTrimmingStats = {
  produce("trimmed-single-end-demux.qzv"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      export TMPDIR="$params.temp_dir" &&
      qiime demux summarize --i-data trimmed-single-end-demux.qza --p-n 500000 --o-visualization trimmed-single-end-demux.qzv && 

      qiime tools export 
        --input-path trimmed-single-end-demux.qzv 
        --output-path exported_trimmed-paired-end-demux
        

    ""","CutadaptTrimmingStats"
    forward input.qza
  }
}



Dada2Denoising = {
  produce("table.qza", "rep-seqs.qza", "denoising-stats.qza"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&      
      export TMPDIR="$params.temp_dir" &&
      qiime dada2 denoise-single 
          --i-demultiplexed-seqs $input  
          --p-trim-left $params.p_trim_left_f 
          --p-trunc-len $params.p_trunc_len_f 
          --o-table table.qza 
          --p-n-threads $LSB_MAX_NUM_PROCESSORS 
          --o-representative-sequences rep-seqs.qza 
          --o-denoising-stats denoising-stats.qza
    ""","Dada2Denoising"
  }
}


Dada2DenoisingStats = {
  produce("denoising-stats.qzv","exported-denoising-stats/metadata.tsv"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      qiime metadata tabulate 
        --m-input-file denoising-stats.qza 
        --o-visualization denoising-stats.qzv && 

      qiime tools export  --input-path denoising-stats.qzv --output-path exported-denoising-stats
    ""","Dada2DenoisingStats"
  }
}

SummarizeFeatureTable = {
  produce("table.qzv"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      qiime feature-table summarize 
        --i-table table.qza 
        --o-visualization table.qzv 
        --m-sample-metadata-file $params.metadata && 

      qiime tools export 
        --input-path table.qzv 
        --output-path exported_table_summary
    ""","SummarizeFeatureTable"
  }
}


AlphaRarification = {
  def lines = new File('exported-denoising-stats/metadata.tsv').readLines()
  def maxReads = lines[2..-1].collect { it.split()[4] as int }.sort().reverse().head()

  if (maxReads == null) {
      println "[${new Date()}] Error: max_reads is empty."
      System.exit(1)
  }

  if (maxReads > 10000) {
      maxReads = (maxReads > 20000) ? 20000 : 10000
  }

  if (maxReads < 1000) {
      def message = "[${new Date()}] Warning: max_reads is less than 1000."
      println message
      new File('.log').append("${message}\n")
      System.exit(1)
  }


  produce("alpha-rarification.qzv"){
    exec """
      source ~/.bashrc &&      
      ${loadQiime2} &&
      qiime diversity alpha-rarefaction 
        --i-table table.qza 
        --p-max-depth $maxReads 
        --m-metadata-file $params.metadata 
        --o-visualization alpha-rarification.qzv
    ""","AlphaRarification"
  }
}

TaxomonyClassification = {
  produce("taxonomy.qza"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      qiime feature-classifier classify-sklearn 
        --i-classifier $params.classifier 
        --i-reads rep-seqs.qza 
        --o-classification taxonomy.qza
    ""","TaxomonyClassification"
  }
}

ExportTaxonomy = {
  produce("exported_taxonomy/taxonomy.tsv"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      qiime tools export 
        --input-path taxonomy.qza 
        --output-path exported_taxonomy
    ""","ExportTaxonomy"
  }
}

TaxaBarplot = {
  produce("taxa-bar-plots.qzv"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      qiime taxa barplot 
        --i-table table.qza 
        --i-taxonomy taxonomy.qza 
        --m-metadata-file $params.metadata 
        --o-visualization taxa-bar-plots.qzv
    ""","TaxaBarplot"
  }
}

TaxaBarplotRarefied = {
  produce("taxa-bar-plots-rarefied.qzv"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      qiime taxa barplot 
        --i-table rarefied_table.qza 
        --i-taxonomy taxonomy.qza 
        --m-metadata-file $params.metadata 
        --o-visualization taxa-bar-plots-rarefied.qzv
    ""","TaxaBarplotRarefied"
  }
}


GenerateRootedTree = {
  produce("rooted-tree.qza"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      qiime phylogeny align-to-tree-mafft-fasttree 
        --i-sequences rep-seqs.qza 
        --o-alignment aligned-rep-seqs.qza 
        --o-masked-alignment masked-aligned-rep-seqs.qza 
        --o-tree unrooted-tree.qza 
        --o-rooted-tree rooted-tree.qza
    ""","GenerateRootedTree"
  }
}

GetSamplingDepth = {
  def Rscript="/gpfs/software/pathology/qiime2/v2021.4.0/envs/qiime2-2021.4/bin/Rscript"
  def process = "${Rscript} -e 'df <- read.csv('exported_table_summary/sample-frequency-detail.csv', header = TRUE); cat(round(quantile(df[[2]], ${percentile} / 100)))'".execute()
  process.waitFor()
  def samplingDepth = process.in.text as int

  //Print the calculated sampling depth
  println "Calculated sampling depth: ${samplingDepth}"

  if (samplingDepth < 3000) {
      samplingDepth = 3000
  }

  if (samplingDepth > 5000) {
      samplingDepth = 5000
  }  
}


CalcAlphaBetaDiversity = {
  
  def samplingDepth = params.depth as int
  
  println "Sampling depth to use: ${samplingDepth}"

  produce("core-metrics-results/shannon_vector.qza"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      [ -d "core-metrics-results" ] && rm -rf "core-metrics-results" &&
      qiime diversity core-metrics-phylogenetic 
        --i-phylogeny rooted-tree.qza 
        --i-table table.qza 
        --m-metadata-file $params.metadata 
        --output-dir core-metrics-results
        --p-sampling-depth $samplingDepth        
        --p-n-jobs $LSB_MAX_NUM_PROCESSORS        
    ""","CalcAlphaBetaDiversity"
  }
}

ExportRepSeq = {
  produce("exported-rep-seqs/dna-sequences.fasta"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      qiime tools export 
        --input-path rep-seqs.qza 
        --output-path exported-rep-seqs       
    ""","exportRepSeq"
  }
}

ExportASV = {
  produce("exported-feature-table/ASV_table.fixed.tsv"){
    exec """
      source ~/.bashrc &&
      ${loadQiime2} &&
      qiime tools export 
        --input-path table.qza 
        --output-path exported-feature-table &&
      
      biom convert 
        -i exported-feature-table/feature-table.biom 
        -o exported-feature-table/ASV_table.tsv 
        --to-tsv &&
      awk 'NR == 1 { next } NR == 2 { sub(/^#/, "") } 1' exported-feature-table/ASV_table.tsv > exported-feature-table/ASV_table.fixed.tsv
    ""","exportASV"
  }
}

PICRUSt2 = {
  produce("picrust_${params.prefix}_out/KO_predicted.tsv.gz",
          "picrust_${params.prefix}_out/EC_predicted.tsv.gz",
          "picrust_${params.prefix}_out/marker_predicted_and_nsti.tsv.gz",
          "picrust_${params.prefix}_out/out.tre"){
    exec """
      source ~/.bashrc &&
      module load Picrust2/14DEC22 &&
      if [ -d "picrust_${params.prefix}_out" ]; then
        rm -rf "picrust_${params.prefix}_out";
      fi &&
      picrust2_pipeline.py -s exported-rep-seqs/dna-sequences.fasta 
                           -i exported-feature-table/ASV_table.fixed.tsv
                           -o "picrust_${params.prefix}_out" 
                           -p $LSB_MAX_NUM_PROCESSORS 
    ""","PICRUSt2"
  }
}


//set the variable denoise to true or false base on the value of the parameter "denoise"
params.denoise = (params.denoise == null) ? false : params.denoise

// params.finalize and params.denoise can't be both true
//params.finalize = !(params.denoise)

run {
  Qiim2ImportSingle + 
  Qiime2DemuxSummarize + 
  CutadaptTrimming.when { params.trim } + 
  CutadaptTrimmingStats.when { params.trim  } +
  Dada2Denoising.when { params.finalize || params.denoise } +
  [ 
    Dada2DenoisingStats.when { params.finalize || params.denoise} , 
    SummarizeFeatureTable.when { params.finalize }, 
    GenerateRootedTree.when { params.finalize }    
  ] +
  [ 
    AlphaRarification.when { params.finalize },   
    TaxomonyClassification.when { params.finalize } +
    [ ExportTaxonomy.when { params.finalize },
      TaxaBarplot.when { params.finalize }       
    ]    
  ] + 
  //CalcAlphaBetaDiversity.when { params.finalize } +
  ExportRepSeq.when { params.finalize } + 
  ExportASV.when { params.finalize } + 
  PICRUSt2.when { params.finalize } 
 }
