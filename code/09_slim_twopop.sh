//scenario:unsampled unknown population builds its own subpopulation, Sanjiang population builds its own subpopulation, and mixed subpopulations are formed
//number of simulated populations: 5


//unknown population, T=10000 years ago (remember to calculate generations)
//K=10000  exponential distribution
//burn in k=10000,after 10000 years enter K2



////general parameters
initialize() {

	initializeSLiMModelType("nonWF");
    defineConstant("K1",14000 );     //pop1 size
    defineConstant("K2",10000 );     //pop2 size
    defineConstant("K3",3000 );     //pop3 size
    initializeMutationRate(6.7e-9);  //mutation rate   //since some mutations will be discarded, it is corrected from 4.8
    defineConstant("r", 1.9e-8);     //recombination rate
    defineConstant("g", 3500);      //number of genes
    defineConstant("gr", 1500);      //gene length

    defineConstant("sampleSize", 20);     //sample size
    defineConstant("seqLength", g * gr);  //genomic size

    //set chromosomes



    // deleterious mutation dominance coefficients   
    defineConstant("h_strDel", 0.01);    //strong deleterious mutation
    defineConstant("h_wkModDel", 0.25);  //weak deleterious mutation

    // deleterious mutations   
	initializeMutationType("m1", h_strDel, "s", "x=rgamma(1,-0.01314833,0.186); if(x < -0.01){return(x);}else{return(0);}");
	initializeMutationType("m2", h_wkModDel, "s", "x=rgamma(1,-0.01314833,0.186); if(x >= -0.01){return(x);}else{return(0);}");


    // gene region
    initializeGenomicElementType("g1", c(m1,m2), c(1,1));

    // different chromosomes have different ratios, separated by commas, so that the sum equals 3500
    gene_chr = c( 766,588,448,357,298,253,237,235,163,155 ); 

    //generating genes, each gene has a length of gr, and the distance between genes is 1 bp
	for (i in 1:g){
		initializeGenomicElement(g1, ((i-1)*gr)+(i-1), (i*gr)+(i-2) );
	}

    //set recombination rate, within genes is 1.9e-8, between genes is 2.8e-5, between chromosomes is 0.5

rates = c();
ends = c();

chr_gene_count = 0;   // gene number of the current chromosome
chr_idx = 0;          // current chromosome index

for (i in 1:g) {
    // current gene's end position
    gene_end = i * gr + (i - 2);
    
    // recombination rate for the gene region
    ends = c(ends, gene_end);
    rates = c(rates, 1.9e-8);
    
    chr_gene_count = chr_gene_count + 1;
    
    // add intergene region if it's not the last gene
    if (i < g) {
        intergene_end = gene_end + 1;  // end of intergene region (1 bp)
        ends = c(ends, intergene_end);
        
        // whether it's a chromosome boundary
        if (chr_gene_count == asInteger(gene_chr[chr_idx])) {
            // reached the end of this chromosome, use interchromosomal recombination rate
            rates = c(rates, 0.5);
            chr_idx = chr_idx + 1;
            chr_gene_count = 0;
        } else {
            //normal gene，use consist recombination rate
            rates = c(rates, 2.8e-5);
        }
    }
}

initializeRecombinationRate(rates, ends);

}





//output
//popolation size，fitness,mutation count    
//potput indicators：fitness，mutation count，heterozygosity，Froh(ROH)，masked load，realized load,homozygous mutation count，heterozygous mutation count


function (s) getStats(o pop, i sampSize)
{

    if (pop.individuals.size() < sampSize) {
        inds = pop.individuals;
    }
    else {
        inds = sample(pop.individuals, sampSize, F);
    }
    
    // obtain population mutation positions and counts
    m = sortBy(inds.haplosomes.mutations, "position"); 
    m_uniq = unique(m);
    m_uniq_polym = m_uniq;
    DAF = sapply(m_uniq, "sum(m == applyValue);");

    // calculate population fitness and various mutation counts
    fitness_population = c();
    m1_population = c();
    m2_population = c();
    ind_het = c();
    mask_load = c();
    realized_load = c();
    hom_mutation_str = c();
    het_mutation_str = c();
    hom_mutation_wk = c();
    het_mutation_wk = c();


    for (individual in inds) {
        // calculating heterozygosity
        indm = sortBy(individual.haplosomes.mutations, "position");
        indm = indm[match(indm, m_uniq_polym) >= 0];
        indm_uniq = unique(indm);

        genotype = sapply(indm_uniq, "sum(indm == applyValue);");

        // revise：no next，seting default values continues
        if (isNULL(genotype) | size(genotype) == 0) {
            ind_het = c(ind_het, 0);
            fitness_population = c(fitness_population, 1);
            m1_population = c(m1_population, 0);
            m2_population = c(m2_population, 0);
            mask_load = c(mask_load, 0);
            realized_load     = c(realized_load, 0);
            hom_mutation_str  = c(hom_mutation_str, 0);
            hom_mutation_wk   = c(hom_mutation_wk, 0);
            het_mutation_str  = c(het_mutation_str, 0);
            het_mutation_wk   = c(het_mutation_wk, 0);
            next;
        }
        
        ind_het = c(ind_het, sum(genotype == 1) / seqLength);

        // sumarize all mutations and unique mutations of the individual
        allmuts = c(individual.haplosomes[0].mutationsOfType(m1),
                    individual.haplosomes[1].mutationsOfType(m1),
                    individual.haplosomes[0].mutationsOfType(m2),
                    individual.haplosomes[1].mutationsOfType(m2));
        uniquemuts = c(individual.uniqueMutationsOfType(m1),
                       individual.uniqueMutationsOfType(m2));

        fitness_individual = c();
        m1_individual = 0;
        m2_individual = 0;
        mask = 0;
        realized = 0;
        hom_str = 0;
        het_str = 0;
        hom_wk = 0;
        het_wk = 0;       

        if (size(uniquemuts) > 0) {
            for (u in uniquemuts) {
                places = (allmuts.id == u.id);
                uu = allmuts[places];
                if (size(uu) == 2) {
                    fitness = 1 + sum(uu.selectionCoeff) / 2;
                    realized = realized + uu.selectionCoeff;
                    if (u.mutationType == m1) {
                        m1_individual = m1_individual + 1;
                        hom_str = hom_str + 1;
                    }
                    if (u.mutationType == m2) {
                        m2_individual = m2_individual + 1;
                        hom_wk = hom_wk + 1;
                    }
                }
                else if (size(uu) == 1) {
                    if (u.mutationType == m1) {
                        het_str = het_str + 1;
                        fitness = 1 + uu.selectionCoeff * h_strDel;
                        mask = mask + (0.5 - h_strDel) * uu.selectionCoeff;
                        realized = realized + uu.selectionCoeff * h_strDel;
                        m1_individual = m1_individual + 1;
                    }
                    if (u.mutationType == m2) {
                        het_wk = het_wk + 1;
                        fitness = 1 + uu.selectionCoeff * h_wkModDel;
                        mask = mask + (0.5 - h_wkModDel) * uu.selectionCoeff;
                        m2_individual = m2_individual + 1;
                        realized = realized + uu.selectionCoeff * h_wkModDel;
                    }
                }
                fitness_individual = c(fitness_individual, fitness);
            }

            fitness_individual = product(fitness_individual);
            fitness_population = c(fitness_population, fitness_individual);
            m1_population = c(m1_population, m1_individual);
            m2_population = c(m2_population, m2_individual);
            mask_load = c(mask_load, mask);
            realized_load = c(realized_load,realized);
            hom_mutation_str = c(hom_mutation_str,hom_str);
            hom_mutation_wk = c(hom_mutation_wk,hom_wk);
            het_mutation_str = c(het_mutation_str,het_str);
            het_mutation_wk = c(het_mutation_wk,het_wk);
        }
        else {
            fitness_population = c(fitness_population, 1);
            m1_population = c(m1_population, 0);
            m2_population = c(m2_population, 0);
            mask_load = c(mask_load, 0);
            realized_load = c(realized_load,0);
            hom_mutation_str = c(hom_mutation_str,0);
            hom_mutation_wk = c(hom_mutation_wk,0);
            het_mutation_str = c(het_mutation_str,0);
            het_mutation_wk = c(het_mutation_wk,0);
        }
    }

    // check，no individuals in the population, return NA
    if (size(fitness_population) == 0) {
        return (pop.individuals.size() + ",NA,NA,NA,NA,NA,NA,NA,NA,NA,NA");
    }

    return (pop.individuals.size() + "," +
            mean(fitness_population) + "," +
            mean(realized_load) + "," +
            mean(mask_load) + "," +
            mean(ind_het) + "," +
            mean(m1_population) + "," +
            mean(m2_population) + "," +
            mean(hom_mutation_str) + "," +
            mean(het_mutation_str) + "," +
            mean(hom_mutation_wk) + "," +
            mean(het_mutation_wk));
}

////first part：burn-in 

// breeding function, randomly select a mate from the subpopulation to cross with the individual
reproduction() {
    if (subpop.individualCount < 2)
        return;
    mate = subpop.sampleIndividuals(1, exclude=individual);
    if (mate.size() == 0)
        return;
    subpop.addCrossed(individual, mate);
}

//output header, define populations
1 early() {
	cat("gen,pop1Size,meanFitness,realized_load,masked_load,het,avgStrDel,avgWkDel,hom_StrDel,het_StrDel,hom_WkDel,het_WkDel,pop2Size,meanFitness,realized_load,masked_load,het,avgStrDel,avgWkDel,hom_StrDel,het_StrDel,hom_WkDel,het_WkDel" + "\n");
	sim.addSubpop("p1", 10);
    sim.addSubpop("p2", 10);
    m1.convertToSubstitution = T;
    m2.convertToSubstitution = T;
}


//initial population size : K1=14000，K2 =10000
1: 140000 early() {
	p1.fitnessScaling = K1 / p1.individualCount;
    p2.fitnessScaling = K2 / p2.individualCount;
}

//output every 1000 generations
1: 140000 late() {
	if (sim.cycle % 1000 == 0) {
		p1stats = getStats(p1, sampleSize);
        p2stats = getStats(p2, sampleSize);
		cat(sim.cycle + "," + p1stats + "," + p2stats +"\n");
		}
}


////first and half part：burn-in to recent

// breeding function, randomly select a mate from the subpopulation to cross with the individual
reproduction() {
    if (subpop.individualCount < 2)
        return;
    mate = subpop.sampleIndividuals(1, exclude=individual);
    if (mate.size() == 0)
        return;
    subpop.addCrossed(individual, mate);
}

//output header, define populations
1 early() {
	cat("gen,pop1Size,meanFitness,realized_load,masked_load,het,avgStrDel,avgWkDel,hom_StrDel,het_StrDel,hom_WkDel,het_WkDel,pop2Size,meanFitness,realized_load,masked_load,het,avgStrDel,avgWkDel,hom_StrDel,het_StrDel,hom_WkDel,het_WkDel" + "\n");
	sim.addSubpop("p1", 10);
    sim.addSubpop("p2", 10);
    m1.convertToSubstitution = T;
    m2.convertToSubstitution = T;
}


//initial population size : K1=14000，K2 =10000
1: 140000 early() {
	p1.fitnessScaling = K1 / p1.individualCount;
    p2.fitnessScaling = K2 / p2.individualCount;
}

//output every 1000 generations
1: 140000 late() {
	if (sim.cycle % 1000 == 0) {
		p1stats = getStats(p1, sampleSize);
        p2stats = getStats(p2, sampleSize);
		cat(sim.cycle + "," + p1stats + "," + p2stats +"\n");
		}
}


////first part：burn-in to recent

140001:140791 early(){
    gen = sim.cycle - 140000;
    startPop1 = 14000.0;
    startPop2 = 10000.0;
    
    // calculate the current population size based on the exponential growth model
    currentK1 = asInteger(round(startPop1-17.2870*gen ));
    currentK2 = asInteger(round(startPop2-12.4981*gen ));
    p1.fitnessScaling = currentK1 / p1.individualCount;
    p2.fitnessScaling = currentK2 / p2.individualCount;
}

140001:140791 late(){
p1stats = getStats(p1, sampleSize);
p2stats = getStats(p2, sampleSize);
cat(sim.cycle + "," + p1stats + "," + p2stats +"\n");
}

////second part：three populations created by splitting 40 individuals each and developed to the present, defined by generation, with each population having a defined size, same as above
140792 early() {   //this generation is the above+1
    sim.addSubpop("p3",0);
    migrants = sample(p1.individuals, 26);
    p3.takeMigrants(migrants);
    migrants = sample(p2.individuals, 14);
    p3.takeMigrants(migrants);
    sim.addSubpop("p4",0);
    migrants = sample(p1.individuals, 40);
    p4.takeMigrants(migrants);
    sim.addSubpop("p5",0);
    migrants = sample(p2.individuals, 40);
    p5.takeMigrants(migrants);
    p1.fitnessScaling = 0.0;     //no ancestor population needed, extinct
    p2.fitnessScaling = 0.0;
    m1.convertToSubstitution = F;
    m2.convertToSubstitution = F;  
    sim.tag = K3;
    cat("gen,K,mixpop,meanFitness,realized_load,masked_load,het,avgStrDel,avgWkDel,hom_StrDel,het_StrDel,hom_WkDel,het_WkDel,deathrate,SanJiang,meanFitness,realized_load,masked_load,het,avgStrDel,avgWkDel,hom_StrDel,het_StrDel,hom_WkDel,het_WkDel,deathrate,Unknown,meanFitness,realized_load,masked_load,het,avgStrDel,avgWkDel,hom_StrDel,het_StrDel,hom_WkDel,het_WkDel,deathrate," + "\n");
    beta1= 0;
    beta2= 0;
    beta3= 0;
    inds = p3.individuals;
    cat(sim.cycle + "," + sim.tag + "," );
}




////third part：future simulation, tentatively simulating 800 generations
140793:141592 early(){
    if (p3.individualCount == 0)
        return;
    if (p4.individualCount == 0)
        return;
    if (p5.individualCount == 0)
        return;    
    inds = p3.individuals;
    //death rate definition, combined with white stork lifespan, beta should be white stork average lifespan divided by generation time and then divided by 2, if generation time is 12, lifespan is 30, beta should be 1.25
	alpha = 0.5;
	beta1 = 0.8 ;    //补齐
	x1 = rgamma(1, mean = alpha, shape=alpha * 10);
	x2 = rgamma(1, mean = beta1, shape=beta1 * 10);
	beta1 = x1/(x1+x2);     

    //individual death
	for(i in inds){
		kill = rbinom(1,1,beta1);
		if(kill==1){
			i.fitnessScaling = 0.0;
		}
	}    

    inds = p4.individuals;
    beta2 = 0.8;
	x1 = rgamma(1, mean = alpha, shape=alpha * 10);
	x2 = rgamma(1, mean = beta2, shape=beta2 * 10);
	beta2 = x1/(x1+x2);    
	for(i in inds){
		kill = rbinom(1,1,beta2);
		if(kill==1){
			i.fitnessScaling = 0.0;
		}
	}    

    inds = p5.individuals;
    beta3 = 0.8;
	x1 = rgamma(1, mean = alpha, shape=alpha * 10);
	x2 = rgamma(1, mean = beta3, shape=beta3 * 10);
	beta3 = x1/(x1+x2);    
	for(i in inds){
		kill = rbinom(1,1,beta3);
		if(kill==1){
			i.fitnessScaling = 0.0;
		}
	}    


    //modify population size, where the current population size is the main factor, and the original carrying capacity is secondary
	sim.tag = asInteger(exp(0.1*log(K3)+0.9*log(sim.tag)+rnorm(n = 1, mean = 0, sd = log10(1.3))));
	p3.fitnessScaling = sim.tag / p3.individualCount;
	p4.fitnessScaling = sim.tag / p4.individualCount;
	p5.fitnessScaling = sim.tag / p5.individualCount;


    //output generation number and current death rate
	cat(sim.cycle + "," + sim.tag + ",");


}


    //output data
140792:141592 late(){
    stats1 = getStats(p3, sampleSize);
    stats2 = getStats(p4, sampleSize);
    stats3 = getStats(p5, sampleSize);
	cat(stats1 + ","+ beta1  + ","+ stats2  + ","+ beta2  + "," +  stats3  + ","+ beta3 +  "\n");
    if (p3.individualCount < 2) {
        cat("The population has gone extinct at generation " +
            sim.cycle + "\n");
        sim.simulationFinished();
    }
    if (p4.individualCount < 2) {
        cat("The population has gone extinct at generation " +
            sim.cycle + "\n");
        sim.simulationFinished();
    }
    if (p5.individualCount < 2) {
        cat("The population has gone extinct at generation " +
            sim.cycle + "\n");
        sim.simulationFinished();
    }
}

141593 early(){
    sim.simulationFinished();
}