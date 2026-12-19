import tensorflow as tf
import tensorflow_probability as tfp
from tensorflow.keras.layers import Input, Dense, Lambda
from tensorflow.keras.models import Model
from tensorflow.keras.optimizers import Adam, SGD

_NUM_PARAMS_GAMMA = 2

# Constructs final layer with the correct activations to constrain the parameters for the gamma distribution
def final_layer_gamma(x):
    # Gets the number of dimensions of the input
    num_dims = len(x.get_shape())
    
    # Separates the parameters
    alpha, beta  = tf.unstack(x, num=_NUM_PARAMS_GAMMA, axis=-1)
    
    # Adds one dimension to make the right shape
    alpha = tf.expand_dims(alpha, -1)
    beta = tf.expand_dims(beta, -1)
        
    # Applies a softplus to make positive
    alpha = tf.keras.activations.softplus(alpha)
    beta = tf.keras.activations.softplus(beta)   
    
    # Joins back together again
    out_tensor = tf.concat((alpha, beta), axis=num_dims-1)
    return out_tensor

def negative_log_likelihood_loss_gamma(y_true, y_pred):
    # Separates the parameters
    alpha, beta  = tf.unstack(y_pred, num=_NUM_PARAMS_GAMMA, axis=-1)
    
    # Adds one dimension to make the right shape
    alpha = tf.expand_dims(alpha, -1)
    beta = tf.expand_dims(beta, -1)

    # Defines distribution and obtain the log probability measurements of the groundtruth data
    dist_gratios = tfp.distributions.Gamma(concentration=alpha,rate=beta)
    probs = -dist_gratios.log_prob(y_true)
    nll = tf.reduce_mean(tf.boolean_mask(probs, tf.math.is_finite(probs)))
    return nll

def create_multi_task_learning_model(num_features):
    # Defines inputs with predefined shape
    inputs = Input(shape=(num_features))

    # Main Branch
    output1 = tf.keras.layers.Dense(96,activation='relu')(inputs) #128
    output2 = tf.keras.layers.Dense(48,activation='relu')(output1)
    output3 = tf.keras.layers.Dense(48,activation='relu')(output2)

    # Axon diameter prediction branch
    output_axon_0 = tf.keras.layers.BatchNormalization()(output3)
    output_axon_1 = tf.keras.layers.Dense(32, activation='relu')(output_axon_0)
    output_axon_2 = tf.keras.layers.Dense(22, activation='relu')(output_axon_1)
    output_axon_4 = tf.keras.layers.Dense(_NUM_PARAMS_GAMMA, activation='relu')(output_axon_2)
    axon_branch = Lambda(final_layer_gamma, name='axon_output')(output_axon_4)

    # g-ratio prediction branch
    output_gratio_0 = tf.keras.layers.BatchNormalization()(output3)
    output_gratio_1 = tf.keras.layers.Dense(32, activation='relu')(output_gratio_0)
    output_gratio_2 = tf.keras.layers.Dense(22, activation='relu')(output_gratio_1)
    output_gratio_4 = tf.keras.layers.Dense(_NUM_PARAMS_GAMMA, activation='relu')(output_gratio_2)
    gratio_branch = Lambda(final_layer_gamma, name='gratio_output')(output_gratio_4)

    # Constructs model
    model = tf.keras.Model(inputs = inputs, outputs = [axon_branch, gratio_branch])
    return model

def compile_multitask_model(model, lr):
    opt = SGD(learning_rate = lr)
    model.compile(optimizer=opt,
                      loss={'axon_output': negative_log_likelihood_loss_gamma, 
                            'gratio_output': negative_log_likelihood_loss_gamma},
                     loss_weights={'axon_output': 1, 'gratio_output': 1})
    return model