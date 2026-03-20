from os.path import exists
import pickle

model='/Volumes/N1/ESM/models/esm1v_t33_650M_UR90S_'
datadir='/Volumes/N1/SIFT/BD/'
workdir='/Volumes/N1/ESM/'
chromosomes = ['Bd1','Bd2','Bd3','Bd4','Bd5']
SIFTfile = 'annotated/sift.scores.tsv'
proteinfile = 'BdistachyonBd21_3_537_v1.2.protein.fa'
fix_transcript_mismatch = True
generate_alternate_mutations = False
reset = False
max_sequence_length = 1022

aminoacid = {"Gly":"G","Ala":"A","Val":"V","Leu":"L","Ile":"I","Pro":"P","Phe":"F","Tyr":"Y","Trp":"W","Ser":"S","Thr":"T","Cys":"C","Met":"M","Asn":"N","Glu":"E","Lys":"K","Arg":"R","His":"H","Gln":"Q","Asp":"D"}

def ALTMUTS(mut):
    muts = []
    for a in aminoacid.values():
        if a != mut[0]:
            muts.append(mut[:-1] + a)
    return(muts)

def MAP(workdir, dataset):
    counter = 0
    transcripts = dict()

    file = open(workdir+'/map.'+dataset+'.tsv')
    header = True
    for line in file:
        if header:
            header = False
            continue

        items = line.strip('\n').split('\t')
        transcript = items[4]
        if transcript not in transcripts:
            transcripts[transcript] = dict()

        transcripts[transcript][items[5]] = "%s\t%s\t%s\t%s\t"%(items[0],items[1],items[2],items[3])
    file.close()

    output = open(workdir+'/scores.'+dataset+'.tsv', 'w')
    output.write("chromosome\tposition\tallele1\tallele2\ttranscript\tmutation\tscore\n")
    for transcript in transcripts:
        file = workdir + '/results.%s/%s.results.tsv'%(dataset,transcript)
        if not exists(file):
            print(file)
            counter += 1
            continue
        file = open(file)

        header = True
        for line in file:
            if header:
                header = False
                continue

            items = line.strip('\n').split(',')
            score = (float(items[2])+float(items[3])+float(items[4])+float(items[5])+float(items[6]))/5
            mutation = items[1]

            output.write(transcripts[transcript][mutation]+"%s\t%s\t%s\n"%(transcript, mutation, score))
        file.close()
    output.close()
    print('%i transcripts not found'%counter)

def SIFT(file):
    map = []
    mutations = dict()
    file = open(file,'r')
    header = True

    for line in file:
        if header:
            header = False
            continue
        items = line.strip('\n').split('\t')
        if len(items) <= 1:
            continue

        # 0 CHROM   
        # 1 POS
        # 2 REF_ALLELE
        # 3 ALT_ALLELE
        # 4 TRANSCRIPT_ID
        # 5 GENE_ID
        # 6 GENE_NAME
        # 7 REGION
        # 8 VARIANT_TYPE
        # 9 REF_AMINO
        # 10 ALT_AMINO
        # 11 AMINO_POS

        chromosome = items[0]
        position = items[1]
        ref = items[2]
        alt = items[3]
        transcript = items[4]
        type = items[8]
        ref_amino = items[9]
        alt_amino = items[10]
        amino_pos = items[11]


        if transcript[len(transcript)-5:] == '.v1.2':
            transcript = transcript[:-5]

        if type == 'NONSYNONYMOUS':
            if int(amino_pos) > max_sequence_length:
                continue
            mutation = ref_amino+amino_pos+alt_amino
            if transcript not in mutations:
                mutations[transcript] = []
            if generate_alternate_mutations:
                for mut in ALTMUTS(mutation):
                    map.append('%s\t%s\t%s\t%s\t%s\t%s\n'%(chromosome, position, ref, alt, transcript, mut))
                    mutations[transcript].append(mut)
            else:
                map.append('%s\t%s\t%s\t%s\t%s\t%s\n'%(chromosome, position, ref, alt, transcript, mutation))
                mutations[transcript].append(mutation)

    file.close()
    return mutations, map

def VCF(file):
    map = []
    mutations = dict()
    file = open(file,'r')
    header = True

    for line in file:
        if line[:2] == '##':
            continue
        if header:
            header = False
            continue
        items = line.strip('\n').split('\t')
        if len(items) <= 1:
            continue

        chromosome = items[0]
        position = items[1]
        allele1 = items[3]
        allele2 = items[4]

        items = items[7].split(';')
        for item in items:
            if item[:4] == 'ANN=':
                infos = item[4:].split('|')

                if infos[1] != 'missense_variant':
                    break

                mutation = None
                transcript = None
                tmpi = None
                tmpw = None

                for index in range(len(infos)):
                    info = infos[index]
                    if info[:2] == 'p.':
                        mutation = aminoacid[info[2:5]] + info[5:-3] + aminoacid[info[-3:]]
                        tmpi = int(info[5:-3])-1
                        tmpw = aminoacid[info[2:5]]
                        if tmpi > max_sequence_length:
                            break
                    elif info == 'transcript':
                        transcript = infos[index+1]

                    if mutation is not None and transcript is not None:
                        if not transcript in transcripts:
                            print('Warning: Transcript %s is referenced but not defined!'%(transcript))
                            break
                        if transcripts[transcript][tmpi] != tmpw:
                            print('Warning: Transcript %s[%i] should be %s but is %s!'%(transcript, tmpi, tmpw, transcripts[transcript][tmpi]))
                            if fix_transcript_mismatch:
                                #Fix the protein transcript
                                transcripts[transcript] = transcripts[transcript][:tmpi] + tmpw + transcripts[transcript][tmpi+1:]
                        if transcript not in mutations:
                            mutations[transcript] = []
                        if generate_alternate_mutations:
                            for mut in ALTMUTS(mutation):
                                map.append('%s\t%s\t%s\t%s\t%s\t%s\n'%(chromosome, position, allele1, allele2, transcript, mut))
                                mutations[transcript].append(mut)
                        else:
                            map.append('%s\t%s\t%s\t%s\t%s\t%s\n'%(chromosome, position, allele1, allele2, transcript, mutation))
                            mutations[transcript].append(mutation)
    file.close()
    return mutations, map

def FASTA(file):
    transcripts = dict()
    file = open(file,'r')
    counter = 0
    transcript = None
    sequence = ''
    for line in file:
        if transcript != None:
            if line[0] != '>':
                sequence += line.strip('\n')
            else:
                transcript_found = True
                if len(sequence) > max_sequence_length:
                    counter += 1
                transcripts[transcript] = sequence.strip('*')
                transcript = None
                sequence = ''
        if transcript == None and line[0] == '>':
            transcript = line[1:].strip('\n').split(' ')[0]
            if transcript[len(transcript)-5:] == '.v1.2':
                transcript = transcript[:-5]

    file.close()
    print('%i (%.2f) transcripts over size limit'%(counter, counter/len(transcripts)))
    return transcripts

VCF_mode = False
predict_mode = True
map_mode = False
dataset = 'bd'

if predict_mode:
    transcripts = FASTA(datadir+proteinfile)
    print('transcripts loaded: %i' % len(transcripts))

    maps = []
    mutations = dict()
    if not VCF_mode:
        mut, map =  SIFT(datadir + SIFTfile)
        maps += map
        mutations.update(mut)
    else:
        for chromosome in chromosomes:
            mut, map =  VCF(datadir + '%s.vcf' % chromosome)
            maps += map
            mutations.update(mut)
    print('mutations loaded: %i'%len(mutations))

    file = open(workdir + '/map.'+dataset+'.tsv', 'w')
    file.write('chromosome\tposition\tallele1\tallele2\ttranscript\tmutation\n')
    for map in maps:
        file.write(map)
    file.close()

    counter = 0
    for transcript in mutations:
        file = open(workdir+'/mutations.%s/%s.tsv'%(dataset,transcript), 'w')
        file.write('mutation\n')
        for mutation in mutations[transcript]:
            file.write('%s\n'%mutation)
        file.close()

    file = open(workdir+'/predict.'+dataset+'.sh','w')
    for transcript in mutations:
        file.write("python predict.py --model-location \"%s1.pt\" \"%s2.pt\" \"%s3.pt\" \"%s4.pt\" \"%s5.pt\" --sequence \"%s\" --mutation-col mutation --dms-input \"%s/mutations.%s/%s.tsv\" --dms-output \"%s/results.%s/%s.results.tsv\" --offset-idx 1 --scoring-strategy wt-marginals\n"%(model,model,model,model,model,transcripts[transcript][:max_sequence_length],workdir,dataset,transcript,workdir,dataset,transcript))
    file.close()

# MAP the scores after running predict.sh script generated above
if map_mode:
    MAP(workdir,dataset)